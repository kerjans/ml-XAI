/* global group, test, ok, eq, deepEq, WISP */
/* Tests for src/shared/trees.js. */
(function () {
    "use strict";

    const ml = WISP.ml;
    const trees = WISP.trees;

    /** A dataset where y depends on one binary column among many noise columns. */
    function sparseProblem(n, cols, seed) {
        const random = ml.rng(seed || 5);
        const rows = [];
        const y = [];
        for (let i = 0; i < n; i++) {
            const row = new Float64Array(cols);
            for (let j = 0; j < cols; j++) row[j] = random() < 0.025 ? 1 : 0;
            row[0] = i % 2;
            rows.push(row);
            y.push(3 * row[0] + 0.1 * (random() - 0.5));
        }
        return { X: ml.fromRows(rows), y };
    }

    group("trees / binning");

    test("a binary column becomes two bins", () => {
        const b = trees.binFeatures(ml.fromRows([[0], [1], [0], [1]]));
        eq(b.nBins[0], 2);
        deepEq(Array.from(b.bins), [0, 1, 0, 1]);
    });

    test("a constant column becomes one bin", () => {
        const b = trees.binFeatures(ml.fromRows([[7], [7], [7]]));
        eq(b.nBins[0], 1);
    });

    test("a continuous column is binned in order", () => {
        const b = trees.binFeatures(ml.fromRows([[1], [2], [3], [4]]));
        eq(b.nBins[0], 4);
        ok(b.bins[0] < b.bins[3], "larger values land in higher bins");
    });

    test("binning is capped at the requested number of bins", () => {
        const rows = Array.from({ length: 100 }, (_, i) => [i]);
        const b = trees.binFeatures(ml.fromRows(rows), 8);
        ok(b.nBins[0] <= 8, "got " + b.nBins[0]);
    });

    test("applyBinning reproduces the training bins", () => {
        const X = ml.fromRows([[0], [1], [0]]);
        const b = trees.binFeatures(X);
        deepEq(Array.from(trees.applyBinning(b, X)), Array.from(b.bins));
    });

    group("trees / sparse index");

    test("sparse binary data gets an index", () => {
        const { X } = sparseProblem(40, 200, 2);
        const binning = trees.binFeatures(X);
        const sparse = trees.buildSparseIndex(binning);
        ok(sparse !== null, "a 2.5% dense fingerprint block qualifies");
        ok(sparse.density < 0.25);
    });

    test("dense continuous data gets no index", () => {
        const rows = Array.from({ length: 20 }, (_, i) => [i, i * 2]);
        eq(trees.buildSparseIndex(trees.binFeatures(ml.fromRows(rows))), null);
    });

    test("a mostly-ones binary matrix gets no index", () => {
        // Columns must actually vary, or they bin to a single zero bin and are
        // trivially "sparse". Here ~80% of bits are set.
        const random = ml.rng(21);
        const rows = Array.from({ length: 40 }, () =>
            Array.from({ length: 10 }, () => (random() < 0.8 ? 1 : 0))
        );
        eq(trees.buildSparseIndex(trees.binFeatures(ml.fromRows(rows))), null);
    });

    group("trees / random forest");

    test("a forest learns a one-feature function", () => {
        const { X, y } = sparseProblem(120, 60, 3);
        const model = new trees.RandomForest({ nEstimators: 20, seed: 1 }).fit(X, y);
        const metrics = ml.regressionMetrics(y, model.predict(X));
        ok(metrics.mae < 0.3, "MAE should be small, got " + metrics.mae);
        ok(metrics.r2 > 0.9, "r2 should be high, got " + metrics.r2);
    });

    test("a forest beats predicting the mean", () => {
        const { X, y } = sparseProblem(120, 60, 4);
        const model = new trees.RandomForest({ nEstimators: 20, seed: 1 }).fit(X, y);
        const fitted = ml.regressionMetrics(y, model.predict(X)).mae;
        const baseline = ml.regressionMetrics(y, new Array(y.length).fill(ml.mean(y))).mae;
        ok(fitted < baseline * 0.5, `fitted ${fitted} vs baseline ${baseline}`);
    });

    test("a forest is reproducible for a seed", () => {
        const { X, y } = sparseProblem(60, 30, 7);
        const a = new trees.RandomForest({ nEstimators: 8, seed: 3 }).fit(X, y).predict(X);
        const b = new trees.RandomForest({ nEstimators: 8, seed: 3 }).fit(X, y).predict(X);
        deepEq(Array.from(a), Array.from(b));
    });

    test("a classifier returns probabilities in range", () => {
        const { X } = sparseProblem(100, 40, 8);
        const labels = Array.from({ length: 100 }, (_, i) => (i % 2 === 0 ? 0 : 1));
        const model = new trees.RandomForest({ nEstimators: 15, seed: 2, classifier: true }).fit(X, labels);
        const proba = model.predict(X);
        ok(Array.from(proba).every((p) => p >= 0 && p <= 1), "all probabilities are in [0,1]");
    });

    test("a classifier separates a learnable split", () => {
        // column 0 is the label, so this is perfectly learnable
        const { X } = sparseProblem(100, 40, 9);
        const labels = [];
        for (let i = 0; i < X.rows; i++) labels.push(X.data[i * X.cols]);
        const model = new trees.RandomForest({ nEstimators: 15, seed: 2, classifier: true }).fit(X, labels);
        const predicted = model.predictClasses(X);
        const accuracy = ml.classificationMetrics(labels, predicted).accuracy;
        ok(accuracy > 0.95, "accuracy " + accuracy);
    });

    test("a classifier handles non-0/1 binary labels like {-1, 1} and {1, 2}", () => {
        const { X } = sparseProblem(100, 40, 14);
        for (const [neg, pos] of [[-1, 1], [1, 2]]) {
            const labels = [];
            for (let i = 0; i < X.rows; i++) labels.push(X.data[i * X.cols] ? pos : neg);
            const model = new trees.RandomForest({ nEstimators: 15, seed: 2, classifier: true }).fit(X, labels);
            const proba = model.predict(X);
            ok(Array.from(proba).every((p) => p >= 0 && p <= 1), "probabilities stay in [0, 1]");
            const predicted = model.predictClasses(X);
            ok(Array.from(predicted).every((v) => v === neg || v === pos), "hard labels match original classes");
            const m = ml.classificationMetrics(labels, predicted);
            deepEq(m.labels, [neg, pos]);
            ok(m.accuracy > 0.95, `accuracy for [${neg}, ${pos}] was ${m.accuracy}`);
        }
    });

    group("trees / histogram gradient boosting");

    test("boosting learns a one-feature function", () => {
        const { X, y } = sparseProblem(120, 60, 5);
        const model = new trees.HistGradientBoostingRegressor({ maxIter: 40, seed: 1 }).fit(X, y);
        const metrics = ml.regressionMetrics(y, model.predict(X));
        ok(metrics.mae < 0.3, "MAE should be small, got " + metrics.mae);
    });

    test("more iterations fit the training data better", () => {
        const { X, y } = sparseProblem(120, 40, 6);
        const few = new trees.HistGradientBoostingRegressor({ maxIter: 3, seed: 1 }).fit(X, y);
        const many = new trees.HistGradientBoostingRegressor({ maxIter: 60, seed: 1 }).fit(X, y);
        const a = ml.regressionMetrics(y, few.predict(X)).mae;
        const b = ml.regressionMetrics(y, many.predict(X)).mae;
        ok(b < a, `60 iterations (${b}) should beat 3 (${a})`);
    });

    test("a zero-iteration model predicts the training mean", () => {
        const { X, y } = sparseProblem(40, 10, 7);
        const model = new trees.HistGradientBoostingRegressor({ maxIter: 0 }).fit(X, y);
        const predicted = model.predict(X);
        ok(Math.abs(predicted[0] - ml.mean(y)) < 1e-9);
    });

    test("boosting works on dense continuous features too", () => {
        const random = ml.rng(12);
        const rows = [];
        const y = [];
        for (let i = 0; i < 100; i++) {
            const a = random() * 4;
            const b = random();
            rows.push([a, b]);
            y.push(2 * a + 0.05 * b);
        }
        const X = ml.fromRows(rows);
        const model = new trees.HistGradientBoostingRegressor({ maxIter: 50, seed: 1 }).fit(X, y);
        const metrics = ml.regressionMetrics(y, model.predict(X));
        ok(metrics.r2 > 0.95, "r2 " + metrics.r2);
    });

    test("boosting is reproducible for a seed", () => {
        const { X, y } = sparseProblem(60, 20, 10);
        const a = new trees.HistGradientBoostingRegressor({ maxIter: 10, seed: 4 }).fit(X, y).predict(X);
        const b = new trees.HistGradientBoostingRegressor({ maxIter: 10, seed: 4 }).fit(X, y).predict(X);
        deepEq(Array.from(a), Array.from(b));
    });

    group("trees / serialisation");

    test("a round-tripped boosting model predicts identically", () => {
        const { X, y } = sparseProblem(100, 40, 21);
        const model = new trees.HistGradientBoostingRegressor({ maxIter: 20, seed: 1 }).fit(X, y);
        const clone = trees.deserializeModel(
            JSON.parse(JSON.stringify(trees.serializeModel(model), replacer), reviver)
        );
        deepEq(Array.from(clone.predict(X)), Array.from(model.predict(X)));
    });

    test("a round-tripped forest predicts identically", () => {
        const { X, y } = sparseProblem(80, 30, 22);
        const model = new trees.RandomForest({ nEstimators: 10, seed: 1 }).fit(X, y);
        const clone = trees.deserializeModel(
            JSON.parse(JSON.stringify(trees.serializeModel(model), replacer), reviver)
        );
        deepEq(Array.from(clone.predict(X)), Array.from(model.predict(X)));
    });

    test("a classifier keeps returning probabilities after a round trip", () => {
        const { X } = sparseProblem(60, 20, 23);
        const labels = [];
        for (let i = 0; i < X.rows; i++) labels.push(X.data[i * X.cols] ? 2 : -1);
        const model = new trees.RandomForest({ nEstimators: 8, seed: 1, classifier: true }).fit(X, labels);
        const clone = trees.deserializeModel(trees.serializeModel(model));
        deepEq(Array.from(clone.predict(X)), Array.from(model.predict(X)));
        deepEq(Array.from(clone.predictClasses(X)), Array.from(model.predictClasses(X)));
        deepEq(clone.classes, [-1, 2]);
    });

    test("serialising drops the training bins", () => {
        const { X, y } = sparseProblem(60, 20, 24);
        const model = new trees.HistGradientBoostingRegressor({ maxIter: 5, seed: 1 }).fit(X, y);
        const data = trees.serializeModel(model);
        eq(data.binning.bins, null, "the discretised training matrix is not shipped");
        ok(data.binning.thresholds.length > 0, "but the thresholds are");
    });

    /** JSON has no typed arrays; these keep the round-trip test honest. */
    function replacer(key, value) {
        if (value instanceof Float64Array || value instanceof Uint8Array) {
            return { __ta: value.constructor.name, v: Array.from(value) };
        }
        return value;
    }
    function reviver(key, value) {
        if (value && value.__ta === "Float64Array") return Float64Array.from(value.v);
        if (value && value.__ta === "Uint8Array") return Uint8Array.from(value.v);
        return value;
    }

    test("predictions generalise to unseen rows", () => {
        const { X, y } = sparseProblem(160, 40, 11);
        const { train, test } = ml.trainTestSplit(X.rows, 6);
        const model = new trees.HistGradientBoostingRegressor({ maxIter: 50, seed: 1 }).fit(
            ml.selectRows(X, train),
            ml.selectValues(y, train)
        );
        const metrics = ml.regressionMetrics(
            ml.selectValues(y, test),
            model.predict(ml.selectRows(X, test))
        );
        ok(metrics.r2 > 0.8, "held-out r2 " + metrics.r2);
    });
})();
