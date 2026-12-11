/* global group, test, ok, eq, deepEq, WISP */
/* Tests for src/shared/ml.js — plain numerics, no chemistry. */
(function () {
    "use strict";

    const ml = WISP.ml;
    const close = (a, b, tol, message) => {
        if (Math.abs(a - b) > (tol === undefined ? 1e-9 : tol)) {
            throw new Error((message ? message + ": " : "") + `expected ${b}, got ${a}`);
        }
    };

    group("ml / matrices");

    test("fromRows builds a row-major matrix", () => {
        const m = ml.fromRows([[1, 2], [3, 4], [5, 6]]);
        eq(m.rows, 3);
        eq(m.cols, 2);
        deepEq(Array.from(m.data), [1, 2, 3, 4, 5, 6]);
    });

    test("selectRows copies the chosen rows in order", () => {
        const m = ml.fromRows([[1, 2], [3, 4], [5, 6]]);
        deepEq(Array.from(ml.selectRows(m, [2, 0]).data), [5, 6, 1, 2]);
    });

    test("selectValues picks the chosen entries", () => {
        deepEq(Array.from(ml.selectValues([10, 20, 30], [2, 0])), [30, 10]);
    });

    group("ml / random");

    test("rng is deterministic for a seed", () => {
        const a = ml.rng(7);
        const b = ml.rng(7);
        eq(a(), b());
        eq(a(), b());
    });

    test("different seeds give different streams", () => {
        ok(ml.rng(1)() !== ml.rng(2)());
    });

    test("shuffle keeps every element", () => {
        const out = ml.shuffle([1, 2, 3, 4, 5], ml.rng(3));
        deepEq(out.slice().sort((x, y) => x - y), [1, 2, 3, 4, 5]);
    });

    group("ml / scaling");

    test("StandardScaler centres and scales", () => {
        const X = ml.fromRows([[1], [2], [3]]);
        const scaled = new ml.StandardScaler().fitTransform(X);
        close(ml.mean(scaled.data), 0, 1e-12, "mean becomes zero");
        close(scaled.data[0], -Math.sqrt(1.5), 1e-9);
    });

    test("StandardScaler leaves a constant column alone", () => {
        const X = ml.fromRows([[5], [5], [5]]);
        const scaled = new ml.StandardScaler().fitTransform(X);
        deepEq(Array.from(scaled.data), [0, 0, 0], "no division by zero");
    });

    test("a fitted scaler transforms new rows with the training statistics", () => {
        const scaler = new ml.StandardScaler().fit(ml.fromRows([[0], [2]]));
        const out = scaler.transform(ml.fromRows([[1]]));
        close(out.data[0], 0, 1e-12, "the training mean maps to zero");
    });

    group("ml / splitting");

    test("trainTestSplit holds out a fifth", () => {
        const { train, test } = ml.trainTestSplit(100, 6);
        eq(test.length, 20);
        eq(train.length, 80);
    });

    test("train and test do not overlap and cover everything", () => {
        const { train, test } = ml.trainTestSplit(37, 6);
        const all = train.concat(test).sort((a, b) => a - b);
        deepEq(all, Array.from({ length: 37 }, (_, i) => i));
    });

    test("trainTestSplit is reproducible for a seed", () => {
        deepEq(ml.trainTestSplit(50, 6).test, ml.trainTestSplit(50, 6).test);
    });

    test("kFold covers every index exactly once across the test folds", () => {
        const folds = ml.kFold(23, 5, 42);
        eq(folds.length, 5);
        const seen = folds.flatMap((f) => f.test).sort((a, b) => a - b);
        deepEq(seen, Array.from({ length: 23 }, (_, i) => i));
    });

    test("each fold's train and test are disjoint", () => {
        for (const fold of ml.kFold(23, 5, 42)) {
            const testSet = new Set(fold.test);
            ok(fold.train.every((i) => !testSet.has(i)));
        }
    });

    group("ml / metrics");

    test("pearson is 1 for a perfect line and -1 when inverted", () => {
        close(ml.pearson([1, 2, 3], [2, 4, 6]), 1, 1e-12);
        close(ml.pearson([1, 2, 3], [-2, -4, -6]), -1, 1e-12);
    });

    test("pearson is NaN without variance", () => {
        ok(Number.isNaN(ml.pearson([1, 1, 1], [1, 2, 3])));
    });

    test("a perfect regression scores zero error", () => {
        const m = ml.regressionMetrics([1, 2, 3], [1, 2, 3]);
        close(m.mae, 0);
        close(m.rmse, 0);
        close(m.R2, 1, 1e-12);
        close(m.r2, 1, 1e-12);
    });

    test("regression errors are computed as ml_helper defines them", () => {
        const m = ml.regressionMetrics([1, 2, 3], [2, 2, 2]);
        close(m.mae, 2 / 3, 1e-12);
        close(m.mse, 2 / 3, 1e-12);
        close(m.maxError, 1, 1e-12);
    });

    test("r2 and R2 are different numbers", () => {
        // A prediction perfectly correlated but wrongly scaled: Pearson r2 is
        // 1 while the coefficient of determination is not.
        const m = ml.regressionMetrics([1, 2, 3], [10, 20, 30]);
        close(m.r2, 1, 1e-12);
        ok(m.R2 < 0, "R2 punishes the scale error: " + m.R2);
    });

    test("classification metrics count a known confusion matrix", () => {
        const m = ml.classificationMetrics([0, 0, 1, 1], [0, 1, 1, 1]);
        close(m.accuracy, 0.75);
        deepEq(m.confusion, [[1, 1], [0, 2]]);
        deepEq(m.labels, [0, 1]);
    });

    test("a perfect classification scores one across the board", () => {
        const m = ml.classificationMetrics([0, 1, 0, 1], [0, 1, 0, 1]);
        close(m.accuracy, 1);
        close(m.precision, 1);
        close(m.recall, 1);
        close(m.f1, 1);
    });

    test("classification metrics handle non-0/1 labels and predicted-only classes", () => {
        const m = ml.classificationMetrics([-1, -1, 1, 1], [-1, 1, 1, 1]);
        close(m.accuracy, 0.75);
        deepEq(m.confusion, [[1, 1], [0, 2]]);
        deepEq(m.labels, [-1, 1]);

        const unseen = ml.classificationMetrics([-1, -1], [-1, 1]);
        close(unseen.accuracy, 0.5);
        deepEq(unseen.labels, [-1, 1]);
        deepEq(unseen.confusion, [[1, 1], [0, 0]]);
    });

    test("crossValClassificationMetrics averages fold accuracy and F1", () => {
        const rows = [];
        const y = [];
        for (let i = 0; i < 40; i++) {
            const label = i % 2 === 0 ? -1 : 1;
            rows.push([label > 0 ? 1 : 0, i % 5]);
            y.push(label);
        }
        const X = ml.fromRows(rows);
        const make = () => ({
            fit() {},
            predictClasses(M) {
                const out = new Float64Array(M.rows);
                for (let i = 0; i < M.rows; i++) out[i] = M.data[i * M.cols] >= 0.5 ? 1 : -1;
                return out;
            },
        });
        const m = ml.crossValClassificationMetrics(make, {}, X, Float64Array.from(y), { folds: 5, seed: 42 });
        close(m.accuracy, 1);
        close(m.precision, 1);
        close(m.recall, 1);
        close(m.f1, 1);
    });

    group("ml / search");

    test("expandGrid produces every combination", () => {
        const combos = ml.expandGrid({ a: [1, 2], b: ["x", "y"] });
        eq(combos.length, 4);
        ok(combos.some((c) => c.a === 2 && c.b === "y"));
    });

    test("expandGrid of an empty grid is one empty combination", () => {
        deepEq(ml.expandGrid({}), [{}]);
    });

    group("ml / permutation importance");

    test("an informative column scores above an irrelevant one", () => {
        // y depends only on column 0.
        const rows = [];
        const y = [];
        const random = ml.rng(11);
        for (let i = 0; i < 60; i++) {
            const a = random();
            const b = random();
            rows.push([a, b]);
            y.push(3 * a);
        }
        const X = ml.fromRows(rows);
        const model = { predict: (M) => Array.from({ length: M.rows }, (_, i) => 3 * M.data[i * M.cols]) };

        const importance = ml.permutationImportance(model, X, y, { repeats: 5, seed: 0 });
        ok(importance[0].mean > 0.5, "column 0 matters: " + importance[0].mean);
        ok(Math.abs(importance[1].mean) < 1e-9, "column 1 does not: " + importance[1].mean);
    });

    test("permutation importance supports custom classification accuracy scoring", () => {
        const rows = [];
        const y = [];
        const random = ml.rng(19);
        for (let i = 0; i < 60; i++) {
            const signal = i % 2;
            rows.push([signal, random()]);
            y.push(signal ? 2 : 1);
        }
        const X = ml.fromRows(rows);
        const model = { predict: (M) => Array.from({ length: M.rows }, (_, i) => M.data[i * M.cols]) };

        const importance = ml.permutationImportance(model, X, y, {
            repeats: 5,
            seed: 0,
            score: (yTrue, yPred) => {
                const hard = Array.from(yPred, (p) => (p >= 0.5 ? 2 : 1));
                return ml.classificationMetrics(yTrue, hard).accuracy;
            },
        });
        ok(importance[0].mean > 0.25, "signal column drops accuracy: " + importance[0].mean);
        ok(Math.abs(importance[1].mean) < 1e-9, "noise column has zero importance: " + importance[1].mean);
    });
})();
