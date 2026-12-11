/*
 * trees.js — the tree learners WISP's deployed path needs.
 *
 * Classic script, dual-loaded. Works on `{data, rows, cols}` matrices from
 * ml.js; no chemistry here.
 *
 * Scope: the web app always runs `fast_run=True, use_GNN=False`, where
 * regression uses HistGradientBoostingRegressor and classification is
 * hard-coded to a random forest whose `predict` returns the positive-class
 * probability. Those two, plus the trees underneath them, are what this file
 * provides. The rest of ml_helper's model zoo belongs to the library path the
 * web app disables.
 *
 * ---------------------------------------------------------------------------
 * Everything is trained on *binned* features
 *
 * Each column is discretised once, up to 256 bins, and every split is chosen
 * from bin boundaries. That is how LightGBM and sklearn's
 * HistGradientBoosting work; sklearn's RandomForest instead searches exact
 * thresholds, so our forest is a close approximation rather than a
 * reproduction. Documented in ROADMAP §6.2.
 *
 * The payoff is specific to this data. Fingerprints are binary, so they bin
 * into exactly 2 values, and they are sparse — about 2.5% of bits are set. A
 * histogram pass can therefore visit only the set bits and recover the zero
 * bin by subtraction, which measured ~35x faster than the dense float64 pass
 * sklearn is obliged to make (app-js/tests/bench-models.html). This is the
 * reason a hand-written implementation can beat a real sklearn in WASM.
 *
 * ---------------------------------------------------------------------------
 * One tree builder, two uses
 *
 * Both learners reduce to the same gradient/hessian formulation:
 *
 *   gain = GL^2/(HL+l2) + GR^2/(HR+l2) - G^2/(H+l2)
 *   leaf = sign * G/(H+l2)
 *
 * With grad = y, hess = 1, l2 = 0 and sign = +1 the leaf is the mean of y and
 * the gain is variance reduction times n — an ordinary regression tree. With
 * grad = prediction - y and sign = -1 it is a boosting step.
 *
 * For binary targets that same variance criterion *is* the Gini criterion:
 * Gini for two classes is 2p(1-p) and the variance of a 0/1 variable is
 * p(1-p), so the split chosen is identical and the leaf value is already the
 * class probability. That is why the classifier here is the regressor applied
 * to 0/1 targets, which is also exactly what ProbabilisticRandomForest does.
 */
(function (scope) {
    "use strict";

    const WISP = (scope.WISP = scope.WISP || {});

    const MAX_BINS = 256;
    /** Below this fraction of set bits, the sparse histogram path pays off. */
    const SPARSE_THRESHOLD = 0.25;

    // --------------------------------------------------------------- binning

    /**
     * Discretise every column. Columns with few distinct values keep them
     * exactly (a binary column becomes 2 bins); the rest get quantile edges.
     *
     * @param {{data: Float64Array, rows: number, cols: number}} X
     * @param {number} [maxBins]
     */
    function binFeatures(X, maxBins) {
        const limit = maxBins || MAX_BINS;
        const { data, rows, cols } = X;
        const bins = new Uint8Array(rows * cols);
        const nBins = new Uint8Array(cols);
        /** @type {Float64Array[]} */
        const thresholds = new Array(cols);

        const column = new Float64Array(rows);
        for (let j = 0; j < cols; j++) {
            for (let i = 0; i < rows; i++) column[i] = data[i * cols + j];

            const sorted = Float64Array.from(column).sort();
            const distinct = [];
            for (let i = 0; i < rows; i++) {
                if (i === 0 || sorted[i] !== sorted[i - 1]) distinct.push(sorted[i]);
                if (distinct.length > limit) break;
            }

            let edges;
            if (distinct.length <= limit) {
                // Exact: midpoints between consecutive distinct values.
                edges = new Float64Array(Math.max(0, distinct.length - 1));
                for (let k = 1; k < distinct.length; k++) edges[k - 1] = (distinct[k - 1] + distinct[k]) / 2;
            } else {
                edges = new Float64Array(limit - 1);
                for (let k = 1; k < limit; k++) {
                    edges[k - 1] = sorted[Math.min(rows - 1, Math.floor((k * rows) / limit))];
                }
            }

            thresholds[j] = edges;
            nBins[j] = edges.length + 1;

            for (let i = 0; i < rows; i++) {
                const value = column[i];
                let bin = 0;
                // Linear scan is fine: most columns here have one edge.
                while (bin < edges.length && value > edges[bin]) bin++;
                bins[i * cols + j] = bin;
            }
        }

        let maxUsed = 1;
        for (let j = 0; j < cols; j++) if (nBins[j] > maxUsed) maxUsed = nBins[j];

        return { bins, nBins, thresholds, rows, cols, maxBins: maxUsed };
    }

    /** Apply an existing binning to new rows. */
    function applyBinning(binning, X) {
        const { rows, cols } = X;
        const bins = new Uint8Array(rows * cols);
        for (let j = 0; j < cols; j++) {
            const edges = binning.thresholds[j];
            for (let i = 0; i < rows; i++) {
                const value = X.data[i * cols + j];
                let bin = 0;
                while (bin < edges.length && value > edges[bin]) bin++;
                bins[i * cols + j] = bin;
            }
        }
        return bins;
    }

    /**
     * When every column is binary and mostly zero, store the set positions per
     * row. The histogram pass then touches only those.
     */
    function buildSparseIndex(binning) {
        const { bins, nBins, rows, cols } = binning;
        for (let j = 0; j < cols; j++) if (nBins[j] > 2) return null;

        let set = 0;
        for (let i = 0; i < bins.length; i++) if (bins[i]) set++;
        if (set > rows * cols * SPARSE_THRESHOLD) return null;

        const rowsIndex = new Array(rows);
        for (let i = 0; i < rows; i++) {
            const base = i * cols;
            const active = [];
            for (let j = 0; j < cols; j++) if (bins[base + j]) active.push(j);
            rowsIndex[i] = Uint16Array.from(active);
        }
        return { rows: rowsIndex, density: set / (rows * cols) };
    }

    // ------------------------------------------------------------- tree core

    /**
     * Grow one tree, best-first, on binned features.
     *
     * @param {object} ctx {binning, sparse, grad, hess}
     * @param {number[]} samples row indices to grow on
     * @param {object} opts {maxLeaves, maxDepth, minSamplesLeaf, l2, sign,
     *                       featuresPerSplit, random}
     */
    function growTree(ctx, samples, opts) {
        const { binning, sparse, grad, hess } = ctx;
        const { cols, bins, nBins, maxBins } = binning;
        const l2 = opts.l2 || 0;
        const sign = opts.sign === undefined ? 1 : opts.sign;
        const minLeaf = opts.minSamplesLeaf || 1;
        const maxLeaves = opts.maxLeaves || 31;
        const maxDepth = opts.maxDepth || 64;

        // Scratch histograms, reused for every node.
        const histG = new Float64Array(cols * maxBins);
        const histH = new Float64Array(cols * maxBins);

        const nodes = [];
        const leafValue = (G, H) => (sign * G) / (H + l2);

        function totals(rows) {
            let G = 0;
            let H = 0;
            for (const i of rows) {
                G += grad[i];
                H += hess[i];
            }
            return { G, H };
        }

        /** Choose the best (feature, bin) split for a node, or null. */
        function bestSplit(rows, G, H) {
            histG.fill(0);
            histH.fill(0);

            if (sparse) {
                // Only the set bits are visited; bin 0 is recovered below.
                for (const i of rows) {
                    const g = grad[i];
                    const h = hess[i];
                    const active = sparse.rows[i];
                    for (let k = 0; k < active.length; k++) {
                        const slot = active[k] * maxBins + 1;
                        histG[slot] += g;
                        histH[slot] += h;
                    }
                }
                for (let j = 0; j < cols; j++) {
                    const slot = j * maxBins;
                    histG[slot] = G - histG[slot + 1];
                    histH[slot] = H - histH[slot + 1];
                }
            } else {
                for (const i of rows) {
                    const g = grad[i];
                    const h = hess[i];
                    const base = i * cols;
                    for (let j = 0; j < cols; j++) {
                        const slot = j * maxBins + bins[base + j];
                        histG[slot] += g;
                        histH[slot] += h;
                    }
                }
            }

            const parent = (G * G) / (H + l2);
            let best = null;

            const features = opts.featuresPerSplit;
            const candidates = features && features < cols ? sampleFeatures(cols, features, opts.random) : null;
            const count = candidates ? candidates.length : cols;

            for (let c = 0; c < count; c++) {
                const j = candidates ? candidates[c] : c;
                const limit = nBins[j];
                if (limit < 2) continue;

                let GL = 0;
                let HL = 0;
                const base = j * maxBins;
                for (let b = 0; b < limit - 1; b++) {
                    GL += histG[base + b];
                    HL += histH[base + b];
                    const GR = G - GL;
                    const HR = H - HL;
                    if (HL < minLeaf || HR < minLeaf) continue;
                    const gain = (GL * GL) / (HL + l2) + (GR * GR) / (HR + l2) - parent;
                    if (!best || gain > best.gain) {
                        best = { feature: j, bin: b, gain, GL, HL, GR, HR };
                    }
                }
            }
            return best && best.gain > 1e-12 ? best : null;
        }

        function makeNode(rows, depth) {
            const { G, H } = totals(rows);
            const node = { value: leafValue(G, H), feature: -1, bin: 0, left: -1, right: -1 };
            const id = nodes.length;
            nodes.push(node);
            return { id, node, rows, depth, G, H };
        }

        const root = makeNode(samples, 0);
        /** Candidate splits, best gain first. */
        const frontier = [];

        function consider(entry) {
            if (entry.depth >= maxDepth || entry.rows.length < 2 * minLeaf) return;
            const split = bestSplit(entry.rows, entry.G, entry.H);
            if (split) frontier.push({ entry, split });
        }

        consider(root);
        let leaves = 1;

        while (frontier.length && leaves < maxLeaves) {
            let bestIndex = 0;
            for (let i = 1; i < frontier.length; i++) {
                if (frontier[i].split.gain > frontier[bestIndex].split.gain) bestIndex = i;
            }
            const { entry, split } = frontier.splice(bestIndex, 1)[0];

            const leftRows = [];
            const rightRows = [];
            for (const i of entry.rows) {
                if (bins[i * cols + split.feature] <= split.bin) leftRows.push(i);
                else rightRows.push(i);
            }
            if (!leftRows.length || !rightRows.length) continue;

            const left = makeNode(leftRows, entry.depth + 1);
            const right = makeNode(rightRows, entry.depth + 1);

            entry.node.feature = split.feature;
            entry.node.bin = split.bin;
            entry.node.left = left.id;
            entry.node.right = right.id;
            leaves++;

            consider(left);
            consider(right);
        }

        return nodes;
    }

    /** Sample `count` distinct feature indices. */
    function sampleFeatures(cols, count, random) {
        const chosen = new Set();
        const pick = random || Math.random;
        let guard = 0;
        while (chosen.size < count && guard < count * 10) {
            chosen.add(Math.floor(pick() * cols));
            guard++;
        }
        return Array.from(chosen);
    }

    /** Run binned rows through a tree. */
    function predictTree(nodes, bins, cols, row) {
        let id = 0;
        while (nodes[id].feature >= 0) {
            const node = nodes[id];
            id = bins[row * cols + node.feature] <= node.bin ? node.left : node.right;
        }
        return nodes[id].value;
    }

    // ----------------------------------------------------------- the models

    /**
     * Infer the sorted [negative, positive] class labels from a binary target
     * vector. When a degenerate fold sees only one class, keep [0, 1] for
     * standard 0/1 targets so probabilities keep their usual meaning.
     * @param {ArrayLike<number>} y
     * @returns {[number, number]}
     */
    function inferBinaryClasses(y) {
        const unique = Array.from(new Set(Array.from(y))).sort((a, b) => a - b);
        if (unique.length >= 2) return [unique[0], unique[1]];
        if (unique.length === 1) {
            if (unique[0] === 0 || unique[0] === 1) return [0, 1];
            return [unique[0], unique[0]];
        }
        return [0, 1];
    }

    /**
     * Random forest. `classifier: true` makes `predict` return the
     * positive-class probability, which is what ProbabilisticRandomForest did
     * and what every downstream attribution in WISP expects.
     *
     * @param {object} [params]
     */
    function RandomForest(params) {
        const p = params || {};
        // `??`-style defaults throughout: `p.x || d` would silently turn a
        // deliberate 0 into the default, which a test caught for maxIter.
        this.nEstimators = p.nEstimators === undefined ? 100 : p.nEstimators;
        this.minSamplesLeaf = p.minSamplesLeaf === undefined ? 1 : p.minSamplesLeaf;
        this.maxDepth = p.maxDepth === undefined ? 32 : p.maxDepth;
        this.maxLeaves = p.maxLeaves === undefined ? 4096 : p.maxLeaves;
        this.seed = p.seed === undefined ? 42 : p.seed;
        this.classifier = Boolean(p.classifier);
        /** Optional [negative, positive] class labels for binary classification. */
        this._fixedClasses =
            Array.isArray(p.classes) && p.classes.length === 2
                ? [p.classes[0], p.classes[1]].sort((a, b) => a - b)
                : null;
        this.classes = this._fixedClasses ? this._fixedClasses.slice() : null;
        /** sklearn's regressor default is every feature; sqrt is far cheaper
         *  on 2048-bit fingerprints and is sklearn's classifier default. */
        this.maxFeatures = p.maxFeatures || "sqrt";
        this.binning = null;
        this.trees = [];
    }

    RandomForest.prototype.fit = function (X, y) {
        const random = WISP.ml.rng(this.seed);
        this.binning = binFeatures(X);
        const sparse = buildSparseIndex(this.binning);

        const n = X.rows;
        let grad;
        if (this.classifier) {
            this.classes = this._fixedClasses ? this._fixedClasses.slice() : inferBinaryClasses(y);
            const pos = this.classes[1];
            grad = new Float64Array(n);
            for (let i = 0; i < n; i++) grad[i] = y[i] === pos ? 1 : 0;
        } else {
            this.classes = null;
            grad = Float64Array.from(y);
        }
        const hess = new Float64Array(n).fill(1);

        const featuresPerSplit =
            this.maxFeatures === "sqrt"
                ? Math.max(1, Math.round(Math.sqrt(X.cols)))
                : this.maxFeatures === "all"
                ? X.cols
                : Math.max(1, Math.round(this.maxFeatures * X.cols));

        this.trees = [];
        for (let t = 0; t < this.nEstimators; t++) {
            const sample = new Array(n);
            for (let i = 0; i < n; i++) sample[i] = Math.floor(random() * n);
            this.trees.push(
                growTree(
                    { binning: this.binning, sparse, grad, hess },
                    sample,
                    {
                        maxLeaves: this.maxLeaves,
                        maxDepth: this.maxDepth,
                        minSamplesLeaf: this.minSamplesLeaf,
                        l2: 0,
                        sign: 1,
                        featuresPerSplit,
                        random,
                    }
                )
            );
        }
        return this;
    };

    RandomForest.prototype.predict = function (X) {
        const bins = applyBinning(this.binning, X);
        const out = new Float64Array(X.rows);
        for (let i = 0; i < X.rows; i++) {
            let total = 0;
            for (const tree of this.trees) total += predictTree(tree, bins, X.cols, i);
            out[i] = this.trees.length ? total / this.trees.length : 0;
        }
        return out;
    };

    /** Threshold predicted positive-class probabilities into original class labels. */
    RandomForest.prototype.classesFromProba = function (proba, threshold) {
        const cut = threshold === undefined ? 0.5 : threshold;
        const neg = this.classes ? this.classes[0] : 0;
        const pos = this.classes ? this.classes[1] : 1;
        const out = new Float64Array(proba.length);
        for (let i = 0; i < proba.length; i++) out[i] = proba[i] >= cut ? pos : neg;
        return out;
    };

    /** Hard labels, for the classification metrics. */
    RandomForest.prototype.predictClasses = function (X, threshold) {
        return this.classesFromProba(this.predict(X), threshold);
    };

    /**
     * Histogram gradient boosting, squared loss.
     * Defaults follow sklearn's HistGradientBoostingRegressor.
     * @param {object} [params]
     */
    function HistGradientBoostingRegressor(params) {
        const p = params || {};
        this.maxIter = p.maxIter === undefined ? 100 : p.maxIter;
        this.learningRate = p.learningRate === undefined ? 0.1 : p.learningRate;
        this.maxLeaves = p.maxLeaves === undefined ? 31 : p.maxLeaves;
        this.maxDepth = p.maxDepth === undefined ? 64 : p.maxDepth;
        this.minSamplesLeaf = p.minSamplesLeaf === undefined ? 20 : p.minSamplesLeaf;
        this.l2 = p.l2 === undefined ? 0 : p.l2;
        this.seed = p.seed === undefined ? 42 : p.seed;
        this.baseline = 0;
        this.binning = null;
        this.trees = [];
    }

    HistGradientBoostingRegressor.prototype.fit = function (X, y) {
        const n = X.rows;
        this.binning = binFeatures(X);
        const sparse = buildSparseIndex(this.binning);
        const random = WISP.ml.rng(this.seed);

        this.baseline = WISP.ml.mean(y);
        const predictions = new Float64Array(n).fill(this.baseline);
        const grad = new Float64Array(n);
        const hess = new Float64Array(n).fill(1);
        const all = Array.from({ length: n }, (_, i) => i);

        this.trees = [];
        for (let iter = 0; iter < this.maxIter; iter++) {
            for (let i = 0; i < n; i++) grad[i] = predictions[i] - y[i];

            const tree = growTree(
                { binning: this.binning, sparse, grad, hess },
                all,
                {
                    maxLeaves: this.maxLeaves,
                    maxDepth: this.maxDepth,
                    minSamplesLeaf: this.minSamplesLeaf,
                    l2: this.l2,
                    sign: -1,
                    random,
                }
            );

            // Fold the shrinkage into the leaves so predict stays a plain sum.
            for (const node of tree) if (node.feature < 0) node.value *= this.learningRate;

            for (let i = 0; i < n; i++) {
                predictions[i] += predictTree(tree, this.binning.bins, X.cols, i);
            }
            this.trees.push(tree);
        }
        return this;
    };

    HistGradientBoostingRegressor.prototype.predict = function (X) {
        const bins = applyBinning(this.binning, X);
        const out = new Float64Array(X.rows).fill(this.baseline);
        for (let i = 0; i < X.rows; i++) {
            let total = out[i];
            for (const tree of this.trees) total += predictTree(tree, bins, X.cols, i);
            out[i] = total;
        }
        return out;
    };

    // ------------------------------------------------- (de)serialisation

    /**
     * A model, reduced to what prediction needs.
     *
     * The binning carries `bins`, the discretised *training* matrix, which can
     * be megabytes and is useless once the trees are grown — only the
     * thresholds are needed to bin new rows. Dropping it is what makes a model
     * cheap enough to post to another worker.
     *
     * @param {any} model
     * @returns {object}
     */
    function serializeModel(model) {
        const binning = model.binning;
        const slim = binning
            ? {
                  nBins: binning.nBins,
                  thresholds: binning.thresholds,
                  cols: binning.cols,
                  maxBins: binning.maxBins,
                  rows: 0,
                  bins: null,
              }
            : null;

        return {
            kind: model instanceof HistGradientBoostingRegressor ? "hgb" : "forest",
            binning: slim,
            trees: model.trees,
            baseline: model.baseline === undefined ? 0 : model.baseline,
            classifier: Boolean(model.classifier),
            classes: model.classes ? model.classes.slice() : null,
        };
    }

    /**
     * Rebuild a model from `serializeModel` output. The result can predict but
     * not be refitted, which is all a worker doing attribution needs.
     * @param {object} data
     */
    function deserializeModel(data) {
        const model =
            data.kind === "hgb"
                ? new HistGradientBoostingRegressor()
                : new RandomForest({ classifier: data.classifier, classes: data.classes });
        model.binning = data.binning;
        model.trees = data.trees;
        if (data.kind === "hgb") model.baseline = data.baseline;
        else model.classes = Array.isArray(data.classes) && data.classes.length === 2 ? data.classes.slice() : null;
        return model;
    }

    WISP.trees = {
        MAX_BINS,
        serializeModel,
        deserializeModel,
        binFeatures,
        applyBinning,
        buildSparseIndex,
        growTree,
        predictTree,
        RandomForest,
        HistGradientBoostingRegressor,
    };
})(self);
