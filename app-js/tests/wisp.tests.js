/* global group, test, ok, eq, deepEq, WISP */
/*
 * Unit tests for src/shared/wisp.js.
 *
 * Hand-computable cases only. Agreement with the Python implementation is
 * checked separately, against generated reference values, in wisp-parity.html.
 */
(function () {
    "use strict";

    const wisp = WISP.wisp;
    const close = (a, b, tol, msg) => {
        if (Math.abs(a - b) > (tol === undefined ? 1e-12 : tol)) {
            throw new Error((msg ? msg + ": " : "") + `expected ${b}, got ${a}`);
        }
    };

    group("wisp / sums");

    test("sumFinite adds the values and treats NaN as zero", () => {
        close(wisp.sumFinite([1, 2, 3]), 6);
        close(wisp.sumFinite([1, NaN, 3]), 4);
        close(wisp.sumFinite([]), 0);
    });

    test("sumFinite skips infinities too", () => {
        // An infinite attribution is a broken one; letting it through would
        // turn one bad molecule into a NaN for the whole dataset.
        close(wisp.sumFinite([1, Infinity, 2]), 3);
    });

    test("sumAt adds only the chosen indices", () => {
        close(wisp.sumAt([10, 20, 30, 40], [0, 2]), 40);
        close(wisp.sumAt([10, 20, 30, 40], []), 0);
        close(wisp.sumAt([10, NaN, 30], [0, 1, 2]), 40);
    });

    test("sumAt ignores an index that is out of range", () => {
        close(wisp.sumAt([1, 2], [0, 5]), 1);
    });

    group("wisp / statistics");

    test("std is the population standard deviation", () => {
        // np.std default is ddof=0: divide by n, not n-1.
        close(wisp.std([2, 4, 4, 4, 5, 5, 7, 9]), 2);
        close(wisp.std([3, 3, 3]), 0);
    });

    test("pearson is 1 for a perfect increasing line", () => {
        close(wisp.pearson([1, 2, 3, 4], [2, 4, 6, 8]), 1, 1e-12);
    });

    test("pearson is -1 for a perfect decreasing line", () => {
        close(wisp.pearson([1, 2, 3, 4], [8, 6, 4, 2]), -1, 1e-12);
    });

    test("r2 squares away the sign", () => {
        close(wisp.pearsonR2([1, 2, 3, 4], [8, 6, 4, 2]), 1, 1e-12);
    });

    test("a flat input gives NaN, as numpy does", () => {
        // np.corrcoef divides by a zero standard deviation here.
        ok(Number.isNaN(wisp.pearson([1, 1, 1], [1, 2, 3])), "flat x");
        ok(Number.isNaN(wisp.pearson([1, 2, 3], [5, 5, 5])), "flat y");
        ok(Number.isNaN(wisp.pearson([1], [2])), "a single point has no correlation");
    });

    group("wisp / sign accuracy");

    test("counts the pairs whose direction matches", () => {
        close(wisp.signAccuracy([1, -1, 2, -2], [3, -3, 4, -4]), 1);
        close(wisp.signAccuracy([1, -1, 2, -2], [3, -3, -4, -4]), 0.75);
        close(wisp.signAccuracy([1, 1], [-1, -1]), 0);
    });

    test("exactly zero counts as not-positive on both sides", () => {
        // Python thresholds with `> 0`, so a zero delta is a zero label.
        close(wisp.signAccuracy([0], [0]), 1, 1e-12, "zero agrees with zero");
        close(wisp.signAccuracy([0], [1]), 0, 1e-12, "zero disagrees with positive");
        close(wisp.signAccuracy([-1], [0]), 1, 1e-12, "negative agrees with zero");
    });

    test("an empty set has no accuracy", () => {
        ok(Number.isNaN(wisp.signAccuracy([], [])));
    });

    group("wisp / histogram");

    test("splits the range into equal bins and counts every value", () => {
        const h = wisp.histogram([0, 1, 2, 3, 4], 4);
        eq(h.counts.length, 4);
        eq(h.binEdges.length, 5);
        close(h.binEdges[0], 0);
        close(h.binEdges[4], 4);
        eq(
            h.counts.reduce((a, b) => a + b, 0),
            5,
            "every value lands in a bin"
        );
    });

    test("the maximum falls in the last bin, not off the end", () => {
        const h = wisp.histogram([0, 10], 2);
        deepEq(h.counts, [1, 1]);
    });

    test("a single repeated value gets a padded range", () => {
        const h = wisp.histogram([5, 5, 5], 4);
        eq(
            h.counts.reduce((a, b) => a + b, 0),
            3
        );
        ok(h.binEdges[0] < 5 && h.binEdges[4] > 5, "the range is widened around the value");
    });

    test("no data gives empty bins rather than throwing", () => {
        const h = wisp.histogram([]);
        deepEq(h.counts, []);
        deepEq(h.binEdges, []);
    });

    group("wisp / pair rows");

    /** Two molecules of three atoms each; atom 0 is the variable part. */
    function fixture() {
        return {
            pairs: [
                {
                    id1: "a",
                    id2: "b",
                    variable1: [0],
                    constant1: [1, 2],
                    variable2: [0],
                    constant2: [1, 2],
                },
            ],
            ctx: {
                attributions: new Map([
                    ["a", [1, 10, 100]],
                    ["b", [2, 20, 200]],
                ]),
                predictions: new Map([
                    ["a", 5],
                    ["b", 3],
                ]),
                targets: new Map([
                    ["a", 7],
                    ["b", 1],
                ]),
                testIds: new Set(),
            },
        };
    }

    test("the three deltas are molecule 1 minus molecule 2", () => {
        const f = fixture();
        const [row] = wisp.pairRows(f.pairs, f.ctx);
        close(row.deltaPrediction, 2);
        close(row.deltaTarget, 6);
        close(row.deltaWhole, 111 - 222);
        close(row.deltaFragment, 1 - 2);
        close(row.deltaConstant, 110 - 220);
    });

    test("whole is the sum of the fragment and constant parts", () => {
        const f = fixture();
        const [row] = wisp.pairRows(f.pairs, f.ctx);
        close(row.deltaWhole, row.deltaFragment + row.deltaConstant, 1e-12);
    });

    test("a pair is training only when neither molecule is held out", () => {
        const f = fixture();
        eq(wisp.pairRows(f.pairs, f.ctx)[0].set, "training");

        const bothTest = fixture();
        bothTest.ctx.testIds = new Set(["a", "b"]);
        eq(wisp.pairRows(bothTest.pairs, bothTest.ctx)[0].set, "test");

        const straddles = fixture();
        straddles.ctx.testIds = new Set(["a"]);
        eq(
            wisp.pairRows(straddles.pairs, straddles.ctx)[0].set,
            "mixed",
            "Python keeps such a pair in neither set"
        );
    });

    test("a pair with a missing attribution or prediction is dropped", () => {
        const noAttr = fixture();
        noAttr.ctx.attributions.delete("b");
        eq(wisp.pairRows(noAttr.pairs, noAttr.ctx).length, 0);

        const noPred = fixture();
        noPred.ctx.predictions.set("a", NaN);
        eq(wisp.pairRows(noPred.pairs, noPred.ctx).length, 0);
    });

    test("a missing target leaves deltaTarget NaN but keeps the row", () => {
        const f = fixture();
        f.ctx.targets.delete("b");
        const [row] = wisp.pairRows(f.pairs, f.ctx);
        ok(Number.isNaN(row.deltaTarget), "no experimental delta");
        close(row.deltaPrediction, 2, 1e-12, "the model side is unaffected");
    });

    group("wisp / analyse");

    /** n pairs whose attribution deltas track the prediction deltas exactly. */
    function perfectPairs(n, testFrom) {
        const pairs = [];
        const attributions = new Map();
        const predictions = new Map();
        const targets = new Map();
        const testIds = new Set();

        for (let i = 0; i < n; i++) {
            const a = `a${i}`;
            const b = `b${i}`;
            // One atom each, so whole and fragment are the same quantity.
            attributions.set(a, [i]);
            attributions.set(b, [0]);
            predictions.set(a, i);
            predictions.set(b, 0);
            targets.set(a, i);
            targets.set(b, 0);
            pairs.push({ id1: a, id2: b, variable1: [0], constant1: [], variable2: [0], constant2: [] });
            if (testFrom !== undefined && i >= testFrom) {
                testIds.add(a);
                testIds.add(b);
            }
        }
        return { pairs, ctx: { attributions, predictions, targets, testIds } };
    }

    test("a perfect explanation scores r2 of 1 and full accuracy", () => {
        const f = perfectPairs(10);
        const out = wisp.analyse(f.pairs, f.ctx);
        close(out.all.r2.predictionWhole, 1, 1e-12);
        close(out.all.r2.predictionFragment, 1, 1e-12);
        close(out.all.accuracy.whole, 1, 1e-12);
        eq(out.all.nPairs, 10);
    });

    test("the constant term is zero when nothing is shared", () => {
        const f = perfectPairs(10);
        const out = wisp.analyse(f.pairs, f.ctx);
        close(out.all.constant.std, 0, 1e-12);
        close(out.all.constant.mean, 0, 1e-12);
    });

    test("training and test are split and counted separately", () => {
        const f = perfectPairs(10, 6);
        const out = wisp.analyse(f.pairs, f.ctx);
        eq(out.training.nPairs, 6);
        eq(out.test.nPairs, 4);
        eq(out.all.nPairs, 10);
        eq(out.nMixed, 0);
    });

    test("pairs that straddle the split are reported, not silently lost", () => {
        const f = perfectPairs(4);
        f.ctx.testIds = new Set(["a0"]);
        const out = wisp.analyse(f.pairs, f.ctx);
        eq(out.nMixed, 1);
        eq(out.training.nPairs, 3);
        eq(out.test.nPairs, 0);
    });

    test("the mixed group is scored, not only counted", () => {
        // 4 pairs; a0/b0 straddle the split, the rest are training.
        const f = perfectPairs(4);
        f.ctx.testIds = new Set(["a0"]);
        const out = wisp.analyse(f.pairs, f.ctx);
        eq(out.mixed.nPairs, 1, "the straddling pair lands in its own group");
        eq(out.training.nPairs, 3);
        eq(out.nMixed, out.mixed.nPairs, "the count and the group agree");
    });

    test("the three groups partition every row", () => {
        const f = perfectPairs(12, 8);
        f.ctx.testIds.add("a0"); // make one training pair straddle instead
        const out = wisp.analyse(f.pairs, f.ctx);
        eq(
            out.training.nPairs + out.test.nPairs + out.mixed.nPairs,
            out.all.nPairs,
            "no row belongs to two groups or to none"
        );
    });

    test("an empty group gives NaN metrics rather than throwing", () => {
        const out = wisp.analyse([], { attributions: new Map(), predictions: new Map() });
        eq(out.all.nPairs, 0);
        eq(out.mixed.nPairs, 0);
        ok(Number.isNaN(out.all.r2.predictionWhole));
        ok(Number.isNaN(out.all.accuracy.whole));
        ok(Number.isNaN(out.mixed.r2.predictionWhole), "an empty mixed group too");
    });
})();
