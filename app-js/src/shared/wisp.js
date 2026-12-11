/**
 * WISP Δ-attribution analytics.
 *
 * This is the question the whole tool exists to answer: when a matched
 * molecular pair differs by one fragment, does the attribution method explain
 * the change the model predicts? Every earlier stage — standardisation,
 * features, the model, the per-atom attributions, the MMPs — feeds these few
 * numbers.
 *
 * Port of WISP/plotting_helper.py (get_r2_and_summed_data_attributions,
 * get_r2_and_summed_data_attributions_const, plot_MMP_correlations,
 * plot_const_histogram) and WISP.py (MMP_accuracy, split_MMPs_by_set).
 *
 * Three Δ quantities per pair, all of them molecule 1 minus molecule 2:
 *
 *   whole     the sum over every atom of the molecule
 *   fragment  the sum over the atoms that differ between the two (the variable
 *             part) — the part the transformation actually changes
 *   constant  the sum over the atoms the two share
 *
 * A faithful attribution method should track Δprediction well on `whole` and
 * on `fragment`, and the `constant` term should sit near zero: the shared part
 * of the molecule ought not to explain a difference between the two. The
 * spread of that constant term is the honesty check, which is why Python plots
 * its histogram with the standard deviation in the legend.
 *
 * Deliberately not a chemistry module: atom index lists arrive already
 * resolved, so this file is pure arithmetic and can be tested on its own.
 *
 * Loaded as a classic script on the main thread and via importScripts in the
 * worker, so it attaches to a global rather than exporting.
 */
(function (global) {
    "use strict";

    const WISP = global.WISP || (global.WISP = {});

    /** matplotlib's default bin count in plot_histogram_one_dataset. */
    const HIST_BINS = 30;

    // ------------------------------------------------------------ statistics

    /**
     * NaN becomes zero, as replace_nan_with_zero does. Python applies this to
     * the attribution arrays before summing: a molecule whose attribution
     * failed should contribute nothing, not poison the sum.
     *
     * @param {ArrayLike<number>} values
     * @returns {number}
     */
    function sumFinite(values) {
        let total = 0;
        for (let i = 0; i < values.length; i++) {
            const v = values[i];
            if (Number.isFinite(v)) total += v;
        }
        return total;
    }

    /**
     * Sum the entries at the given indices, NaN counted as zero.
     * Port of get_unmatched_attributions.
     *
     * @param {ArrayLike<number>} values
     * @param {ArrayLike<number>} indices
     * @returns {number}
     */
    function sumAt(values, indices) {
        let total = 0;
        for (let i = 0; i < indices.length; i++) {
            const v = values[indices[i]];
            if (Number.isFinite(v)) total += v;
        }
        return total;
    }

    /** @param {ArrayLike<number>} xs */
    function mean(xs) {
        if (!xs.length) return NaN;
        let total = 0;
        for (let i = 0; i < xs.length; i++) total += xs[i];
        return total / xs.length;
    }

    /**
     * Population standard deviation, matching np.std's default ddof=0.
     * @param {ArrayLike<number>} xs
     */
    function std(xs) {
        if (!xs.length) return NaN;
        const m = mean(xs);
        let acc = 0;
        for (let i = 0; i < xs.length; i++) {
            const d = xs[i] - m;
            acc += d * d;
        }
        return Math.sqrt(acc / xs.length);
    }

    /**
     * Pearson correlation. NaN when either input has no spread, which is what
     * np.corrcoef returns there (it divides by a zero standard deviation).
     *
     * @param {ArrayLike<number>} xs
     * @param {ArrayLike<number>} ys
     */
    function pearson(xs, ys) {
        const n = Math.min(xs.length, ys.length);
        if (n < 2) return NaN;
        const mx = mean(xs);
        const my = mean(ys);
        let sxy = 0;
        let sxx = 0;
        let syy = 0;
        for (let i = 0; i < n; i++) {
            const dx = xs[i] - mx;
            const dy = ys[i] - my;
            sxy += dx * dy;
            sxx += dx * dx;
            syy += dy * dy;
        }
        if (sxx === 0 || syy === 0) return NaN;
        return sxy / Math.sqrt(sxx * syy);
    }

    /**
     * The r² Python reports: np.corrcoef(a, b)[0,1] ** 2.
     *
     * Note this is a squared *correlation*, not the coefficient of
     * determination — it cannot be negative, and it does not care whether the
     * two agree in scale or even in sign, only that they move together.
     */
    function pearsonR2(xs, ys) {
        const r = pearson(xs, ys);
        return r * r;
    }

    /**
     * Does the attribution get the *direction* of the change right?
     * Port of MMP_accuracy: both sides are thresholded at zero and compared.
     * A delta of exactly zero counts as not-positive on both sides.
     *
     * @param {ArrayLike<number>} truth predicted deltas
     * @param {ArrayLike<number>} estimate summed attribution deltas
     * @returns {number} fraction in [0, 1], or NaN when there is nothing to score
     */
    function signAccuracy(truth, estimate) {
        const n = Math.min(truth.length, estimate.length);
        if (!n) return NaN;
        let hits = 0;
        for (let i = 0; i < n; i++) {
            if (truth[i] > 0 === estimate[i] > 0) hits++;
        }
        return hits / n;
    }

    /**
     * Equal-width histogram over the data range, as matplotlib's hist does
     * with an integer `bins`. The last bin is closed on the right so the
     * maximum lands inside it rather than falling off the end.
     *
     * @param {ArrayLike<number>} values
     * @param {number} [bins]
     * @returns {{binEdges: number[], counts: number[], min: number, max: number}}
     */
    function histogram(values, bins) {
        const nBins = bins === undefined ? HIST_BINS : bins;
        const finite = [];
        for (let i = 0; i < values.length; i++) {
            if (Number.isFinite(values[i])) finite.push(values[i]);
        }
        if (!finite.length || nBins < 1) {
            return { binEdges: [], counts: [], min: NaN, max: NaN };
        }

        let lo = Math.min.apply(null, finite);
        let hi = Math.max.apply(null, finite);
        if (lo === hi) {
            // matplotlib pads a degenerate range rather than dividing by zero.
            lo -= 0.5;
            hi += 0.5;
        }

        const width = (hi - lo) / nBins;
        const binEdges = [];
        for (let i = 0; i <= nBins; i++) binEdges.push(lo + width * i);

        const counts = new Array(nBins).fill(0);
        for (const v of finite) {
            let slot = Math.floor((v - lo) / width);
            if (slot < 0) slot = 0;
            if (slot >= nBins) slot = nBins - 1;
            counts[slot]++;
        }
        return { binEdges, counts, min: lo, max: hi };
    }

    // ----------------------------------------------------------- per-pair Δs

    /**
     * Build one analytics row per matched pair.
     *
     * A pair is dropped when either molecule is missing an attribution or a
     * prediction. Python would raise there; silently skipping is the sane
     * choice in a browser, and the caller sees the count fall.
     *
     * @param {Array<any>} pairs each with id1, id2 and resolved index lists
     *   `variable1`/`constant1`/`variable2`/`constant2`
     * @param {{attributions: Map<string, ArrayLike<number>>,
     *          predictions: Map<string, number>,
     *          targets?: Map<string, number>,
     *          testIds?: Set<string>}} ctx
     * @returns {Array<any>}
     */
    function pairRows(pairs, ctx) {
        const rows = [];
        const targets = ctx.targets || new Map();
        const testIds = ctx.testIds || new Set();

        for (const pair of pairs) {
            const attr1 = ctx.attributions.get(pair.id1);
            const attr2 = ctx.attributions.get(pair.id2);
            const pred1 = ctx.predictions.get(pair.id1);
            const pred2 = ctx.predictions.get(pair.id2);
            if (!attr1 || !attr2) continue;
            if (!Number.isFinite(pred1) || !Number.isFinite(pred2)) continue;

            const sumWhole1 = sumFinite(attr1);
            const sumWhole2 = sumFinite(attr2);
            const sumVar1 = sumAt(attr1, pair.variable1 || []);
            const sumVar2 = sumAt(attr2, pair.variable2 || []);
            const sumConst1 = sumAt(attr1, pair.constant1 || []);
            const sumConst2 = sumAt(attr2, pair.constant2 || []);

            const target1 = targets.get(pair.id1);
            const target2 = targets.get(pair.id2);

            // Python keeps only pairs whose molecules are both train or both
            // test; one of each belongs to neither set.
            const in1 = testIds.has(pair.id1);
            const in2 = testIds.has(pair.id2);
            const set = in1 && in2 ? "test" : !in1 && !in2 ? "training" : "mixed";

            rows.push({
                id1: pair.id1,
                id2: pair.id2,
                smiles1: pair.smiles1,
                smiles2: pair.smiles2,
                transformation: pair.transformation,
                set,
                deltaPrediction: pred1 - pred2,
                deltaTarget:
                    Number.isFinite(target1) && Number.isFinite(target2)
                        ? target1 - target2
                        : NaN,
                deltaWhole: sumWhole1 - sumWhole2,
                deltaFragment: sumVar1 - sumVar2,
                deltaConstant: sumConst1 - sumConst2,
                nVariable1: (pair.variable1 || []).length,
                nVariable2: (pair.variable2 || []).length,
            });
        }
        return rows;
    }

    /**
     * The numbers Python prints and plots, for one group of rows.
     *
     * @param {Array<any>} rows
     */
    function metricsFor(rows) {
        const dPred = rows.map((r) => r.deltaPrediction);
        const dWhole = rows.map((r) => r.deltaWhole);
        const dFrag = rows.map((r) => r.deltaFragment);
        const dConst = rows.map((r) => r.deltaConstant);

        // Δtarget is only defined where both molecules carried a measurement.
        const withTarget = rows.filter((r) => Number.isFinite(r.deltaTarget));

        return {
            nPairs: rows.length,
            r2: {
                // Δprediction vs Δattribution: does the explanation follow the model?
                predictionWhole: pearsonR2(dPred, dWhole),
                predictionFragment: pearsonR2(dPred, dFrag),
                predictionConstant: pearsonR2(dPred, dConst),
                // Δexperiment vs Δattribution: does it follow reality?
                targetWhole: pearsonR2(
                    withTarget.map((r) => r.deltaTarget),
                    withTarget.map((r) => r.deltaWhole)
                ),
            },
            accuracy: {
                whole: signAccuracy(dPred, dWhole),
                fragment: signAccuracy(dPred, dFrag),
            },
            constant: {
                std: std(dConst),
                mean: mean(dConst),
                histogram: histogram(dConst),
            },
        };
    }

    /**
     * Full analysis: per-pair rows plus metrics for the training pairs, the
     * test pairs, and everything together.
     *
     * Python only ever reports the two sets separately; `all` and `mixed` are
     * here because the panel shows a headline figure, a dataset too small to
     * split would otherwise show nothing at all, and the pairs that straddle
     * the split are too numerous to leave unaccounted for.
     *
     * @param {Array<any>} pairs
     * @param {any} ctx see pairRows
     */
    function analyse(pairs, ctx) {
        const rows = pairRows(pairs, ctx);
        const training = rows.filter((r) => r.set === "training");
        const test = rows.filter((r) => r.set === "test");
        const mixed = rows.filter((r) => r.set === "mixed");

        return {
            rows,
            nMixed: mixed.length,
            training: metricsFor(training),
            test: metricsFor(test),
            // Pairs with one molecule either side of the split. Python drops
            // these; they are reported here because on delaney they are 282 of
            // 944 pairs, and a number that large should not vanish silently.
            mixed: metricsFor(mixed),
            all: metricsFor(rows),
        };
    }

    WISP.wisp = {
        HIST_BINS,
        sumFinite,
        sumAt,
        mean,
        std,
        pearson,
        pearsonR2,
        signAccuracy,
        histogram,
        pairRows,
        metricsFor,
        analyse,
    };
})(typeof self !== "undefined" ? self : globalThis);
