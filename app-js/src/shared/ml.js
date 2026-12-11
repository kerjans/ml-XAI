/*
 * ml.js — preprocessing, splitting, metrics and model search.
 *
 * Classic script, dual-loaded. No chemistry, no RDKit: everything here works
 * on plain numeric matrices, so it is fully testable.
 *
 * Matrices are `{data: Float64Array, rows, cols}` in row-major order — one
 * flat buffer rather than an array of arrays, because the model code walks
 * them repeatedly and the allocation churn is worth avoiding.
 *
 * Metric definitions follow ml_helper.py exactly, including its two different
 * "r squared" values:
 *   r2  squared Pearson correlation, np.corrcoef(y, yhat)[0,1] ** 2
 *   R2  1 - RMSE_z^2 / RMSE_n^2, the usual coefficient of determination
 * They are not the same number and WISP reports both.
 */
(function (scope) {
    "use strict";

    const WISP = (scope.WISP = scope.WISP || {});

    // ------------------------------------------------------------- matrices

    /**
     * @param {number} rows
     * @param {number} cols
     * @returns {{data: Float64Array, rows: number, cols: number}}
     */
    function zeros(rows, cols) {
        return { data: new Float64Array(rows * cols), rows, cols };
    }

    /** Stack row vectors into a matrix. @param {ArrayLike<number>[]} list */
    function fromRows(list) {
        const rows = list.length;
        const cols = rows ? list[0].length : 0;
        const m = zeros(rows, cols);
        for (let i = 0; i < rows; i++) m.data.set(list[i], i * cols);
        return m;
    }

    /** A view-free copy of selected rows. */
    function selectRows(matrix, indices) {
        const out = zeros(indices.length, matrix.cols);
        for (let i = 0; i < indices.length; i++) {
            const src = indices[i] * matrix.cols;
            out.data.set(matrix.data.subarray(src, src + matrix.cols), i * matrix.cols);
        }
        return out;
    }

    /** @param {number[]} indices */
    function selectValues(values, indices) {
        const out = new Float64Array(indices.length);
        for (let i = 0; i < indices.length; i++) out[i] = values[indices[i]];
        return out;
    }

    // --------------------------------------------------------------- random

    /** Deterministic PRNG (mulberry32), so every run is reproducible. */
    function rng(seed) {
        let a = seed >>> 0;
        return function () {
            a = (a + 0x6d2b79f5) >>> 0;
            let t = Math.imul(a ^ (a >>> 15), 1 | a);
            t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
            return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
        };
    }

    /** Fisher-Yates, in place. */
    function shuffle(array, random) {
        for (let i = array.length - 1; i > 0; i--) {
            const j = Math.floor(random() * (i + 1));
            const tmp = array[i];
            array[i] = array[j];
            array[j] = tmp;
        }
        return array;
    }

    // -------------------------------------------------------------- scaling

    /**
     * StandardScaler. Zero-variance columns are left alone rather than
     * dividing by zero — sklearn does the same.
     */
    function StandardScaler() {
        this.mean = null;
        this.scale = null;
    }

    StandardScaler.prototype.fit = function (X) {
        const { data, rows, cols } = X;
        this.mean = new Float64Array(cols);
        this.scale = new Float64Array(cols);
        if (!rows) return this;

        for (let i = 0; i < rows; i++) {
            const base = i * cols;
            for (let j = 0; j < cols; j++) this.mean[j] += data[base + j];
        }
        for (let j = 0; j < cols; j++) this.mean[j] /= rows;

        for (let i = 0; i < rows; i++) {
            const base = i * cols;
            for (let j = 0; j < cols; j++) {
                const d = data[base + j] - this.mean[j];
                this.scale[j] += d * d;
            }
        }
        for (let j = 0; j < cols; j++) {
            const variance = this.scale[j] / rows;
            this.scale[j] = variance > 1e-12 ? Math.sqrt(variance) : 1;
        }
        return this;
    };

    StandardScaler.prototype.transform = function (X) {
        const out = zeros(X.rows, X.cols);
        for (let i = 0; i < X.rows; i++) {
            const base = i * X.cols;
            for (let j = 0; j < X.cols; j++) {
                out.data[base + j] = (X.data[base + j] - this.mean[j]) / this.scale[j];
            }
        }
        return out;
    };

    StandardScaler.prototype.fitTransform = function (X) {
        return this.fit(X).transform(X);
    };

    // ------------------------------------------------------------ splitting

    /**
     * The 80/20 split from ml_helper.split_data: sample round(n/5) rows for
     * test, keep the rest for training. Not stratified, as in Python.
     */
    function trainTestSplit(n, seed) {
        const indices = shuffle(
            Array.from({ length: n }, (_, i) => i),
            rng(seed === undefined ? 6 : seed)
        );
        const nTest = Math.round(n / 5);
        const test = indices.slice(0, nTest).sort((a, b) => a - b);
        const train = indices.slice(nTest).sort((a, b) => a - b);
        return { train, test };
    }

    /** KFold(n_splits, shuffle=True, random_state=seed). */
    function kFold(n, splits, seed) {
        const indices = shuffle(
            Array.from({ length: n }, (_, i) => i),
            rng(seed === undefined ? 42 : seed)
        );
        const folds = [];
        for (let k = 0; k < splits; k++) {
            const test = [];
            for (let i = k; i < n; i += splits) test.push(indices[i]);
            const testSet = new Set(test);
            const train = indices.filter((i) => !testSet.has(i));
            folds.push({ train: train.sort((a, b) => a - b), test: test.sort((a, b) => a - b) });
        }
        return folds;
    }

    // -------------------------------------------------------------- metrics

    function mean(values) {
        let total = 0;
        for (let i = 0; i < values.length; i++) total += values[i];
        return values.length ? total / values.length : 0;
    }

    /** Pearson correlation; returns NaN when either side has no variance. */
    function pearson(a, b) {
        const n = a.length;
        if (!n) return NaN;
        const ma = mean(a);
        const mb = mean(b);
        let num = 0;
        let da = 0;
        let db = 0;
        for (let i = 0; i < n; i++) {
            const x = a[i] - ma;
            const y = b[i] - mb;
            num += x * y;
            da += x * x;
            db += y * y;
        }
        if (da <= 0 || db <= 0) return NaN;
        return num / Math.sqrt(da * db);
    }

    /**
     * The regression metric set ml_helper reports.
     * @param {ArrayLike<number>} yTrue
     * @param {ArrayLike<number>} yPred
     */
    function regressionMetrics(yTrue, yPred) {
        const n = yTrue.length;
        let absSum = 0;
        let sqSum = 0;
        let maxErr = 0;
        for (let i = 0; i < n; i++) {
            const err = yTrue[i] - yPred[i];
            const abs = Math.abs(err);
            absSum += abs;
            sqSum += err * err;
            if (abs > maxErr) maxErr = abs;
        }
        const mse = n ? sqSum / n : 0;
        const rmseZ = Math.sqrt(mse);

        const my = mean(yTrue);
        let varSum = 0;
        for (let i = 0; i < n; i++) varSum += (yTrue[i] - my) * (yTrue[i] - my);
        const rmseN = Math.sqrt(n ? varSum / n : 0);

        const r = pearson(yTrue, yPred);
        return {
            r2: Number.isNaN(r) ? NaN : r * r,
            R2: rmseN > 0 ? 1 - (rmseZ * rmseZ) / (rmseN * rmseN) : NaN,
            mae: n ? absSum / n : 0,
            rmse: rmseZ,
            mse,
            maxError: maxErr,
        };
    }

    /**
     * Accuracy plus weighted precision/recall/F1 and the confusion matrix,
     * matching get_and_train_class_model's `average="weighted"`.
     */
    function classificationMetrics(yTrue, yPred) {
        const labelSet = new Set();
        for (let i = 0; i < yTrue.length; i++) labelSet.add(yTrue[i]);
        for (let i = 0; i < yPred.length; i++) labelSet.add(yPred[i]);
        const labels = Array.from(labelSet).sort((a, b) => a - b);
        const index = new Map(labels.map((l, i) => [l, i]));
        const k = labels.length;

        const confusion = Array.from({ length: k }, () => new Array(k).fill(0));
        let correct = 0;
        for (let i = 0; i < yTrue.length; i++) {
            const t = index.get(yTrue[i]);
            const p = index.get(yPred[i]);
            if (t === undefined || p === undefined) continue;
            confusion[t][p]++;
            if (t === p) correct++;
        }

        let precision = 0;
        let recall = 0;
        let f1 = 0;
        const n = yTrue.length;
        for (let c = 0; c < k; c++) {
            let tp = confusion[c][c];
            let predicted = 0;
            let actual = 0;
            for (let j = 0; j < k; j++) {
                predicted += confusion[j][c];
                actual += confusion[c][j];
            }
            const p = predicted ? tp / predicted : 0;
            const r = actual ? tp / actual : 0;
            const f = p + r ? (2 * p * r) / (p + r) : 0;
            const weight = n ? actual / n : 0;
            precision += p * weight;
            recall += r * weight;
            f1 += f * weight;
        }

        return {
            accuracy: n ? correct / n : 0,
            precision,
            recall,
            f1,
            confusion,
            labels,
        };
    }

    // --------------------------------------------------------------- search

    /**
     * Expand a parameter grid into every combination.
     * @param {Record<string, any[]>} grid
     */
    function expandGrid(grid) {
        const keys = Object.keys(grid);
        let combos = [{}];
        for (const key of keys) {
            const next = [];
            for (const combo of combos) {
                for (const value of grid[key]) {
                    next.push(Object.assign({}, combo, { [key]: value }));
                }
            }
            combos = next;
        }
        return combos;
    }

    /**
     * Successive-halving random search, the shape of HalvingRandomSearchCV:
     * start with many candidates on few samples, keep the best 1/factor each
     * round and give the survivors more data.
     *
     * The numbers will not match sklearn's — the candidate sample and the fold
     * assignment differ — but the procedure does. See ROADMAP §6.2.
     *
     * @param {(params: object) => any} makeModel
     * @param {Record<string, any[]>} grid
     * @param {any} X
     * @param {ArrayLike<number>} y
     * @param {{score: (yTrue: any, yPred: any) => number, folds?: number, factor?: number,
     *          maxCandidates?: number, minResources?: number, seed?: number}} opts
     */
    function halvingRandomSearch(makeModel, grid, X, y, opts) {
        const factor = opts.factor || 3;
        const seed = opts.seed === undefined ? 42 : opts.seed;
        const random = rng(seed);

        let candidates = expandGrid(grid);
        shuffle(candidates, random);
        if (opts.maxCandidates && candidates.length > opts.maxCandidates) {
            candidates = candidates.slice(0, opts.maxCandidates);
        }
        if (!candidates.length) candidates = [{}];

        let resources = Math.max(
            opts.minResources || 20,
            Math.floor(X.rows / Math.pow(factor, Math.max(0, Math.ceil(Math.log(candidates.length) / Math.log(factor)))))
        );

        const order = shuffle(Array.from({ length: X.rows }, (_, i) => i), rng(seed + 1));
        let best = { params: candidates[0], score: -Infinity };

        while (candidates.length) {
            const take = Math.min(X.rows, resources);
            const subset = order.slice(0, take);
            const Xs = selectRows(X, subset);
            const ys = selectValues(y, subset);

            const scored = candidates.map((params) => ({
                params,
                score: crossValScore(makeModel, params, Xs, ys, opts),
            }));
            scored.sort((a, b) => b.score - a.score);

            if (scored[0].score > best.score) best = scored[0];
            if (candidates.length === 1 || take >= X.rows) break;

            candidates = scored.slice(0, Math.max(1, Math.floor(scored.length / factor))).map((s) => s.params);
            resources *= factor;
        }
        return best;
    }

    /** Mean cross-validated score for one parameter set. */
    function crossValScore(makeModel, params, X, y, opts) {
        const folds = kFold(X.rows, Math.min(opts.folds || 5, Math.max(2, X.rows)), opts.seed);
        let total = 0;
        let used = 0;
        for (const fold of folds) {
            if (!fold.train.length || !fold.test.length) continue;
            const model = makeModel(params);
            model.fit(selectRows(X, fold.train), selectValues(y, fold.train));
            const predicted = model.predict(selectRows(X, fold.test));
            const score = opts.score(selectValues(y, fold.test), predicted);
            if (Number.isFinite(score)) {
                total += score;
                used++;
            }
        }
        return used ? total / used : -Infinity;
    }

    /**
     * Cross-validated metrics, mirroring the manual 5-fold loop that
     * hp_search_helper runs after its search.
     */
    function crossValMetrics(makeModel, params, X, y, opts) {
        const folds = kFold(X.rows, (opts && opts.folds) || 5, opts && opts.seed);
        const totals = { r2: 0, R2: 0, mae: 0, rmse: 0 };
        let used = 0;
        for (const fold of folds) {
            if (!fold.train.length || !fold.test.length) continue;
            const model = makeModel(params);
            model.fit(selectRows(X, fold.train), selectValues(y, fold.train));
            const predicted = model.predict(selectRows(X, fold.test));
            const m = regressionMetrics(selectValues(y, fold.test), predicted);
            if (Number.isFinite(m.mae)) {
                totals.r2 += Number.isFinite(m.r2) ? m.r2 : 0;
                totals.R2 += Number.isFinite(m.R2) ? m.R2 : 0;
                totals.mae += m.mae;
                totals.rmse += m.rmse;
                used++;
            }
        }
        if (!used) return { r2: NaN, R2: NaN, mae: Infinity, rmse: Infinity };
        return { r2: totals.r2 / used, R2: totals.R2 / used, mae: totals.mae / used, rmse: totals.rmse / used };
    }

    /**
     * Cross-validated classification metrics (accuracy and weighted
     * precision/recall/F1), averaged across folds.
     */
    function crossValClassificationMetrics(makeModel, params, X, y, opts) {
        const folds = kFold(X.rows, (opts && opts.folds) || 5, opts && opts.seed);
        const totals = { accuracy: 0, precision: 0, recall: 0, f1: 0 };
        let used = 0;
        for (const fold of folds) {
            if (!fold.train.length || !fold.test.length) continue;
            const model = makeModel(params);
            model.fit(selectRows(X, fold.train), selectValues(y, fold.train));
            const Xfold = selectRows(X, fold.test);
            let predicted;
            if (typeof model.predictClasses === "function") {
                predicted = model.predictClasses(Xfold);
            } else {
                const proba = model.predict(Xfold);
                predicted = new Float64Array(proba.length);
                for (let i = 0; i < proba.length; i++) predicted[i] = proba[i] >= 0.5 ? 1 : 0;
            }
            const m = classificationMetrics(selectValues(y, fold.test), predicted);
            totals.accuracy += m.accuracy;
            totals.precision += m.precision;
            totals.recall += m.recall;
            totals.f1 += m.f1;
            used++;
        }
        if (!used) return { accuracy: NaN, precision: NaN, recall: NaN, f1: NaN };
        return {
            accuracy: totals.accuracy / used,
            precision: totals.precision / used,
            recall: totals.recall / used,
            f1: totals.f1 / used,
        };
    }

    // --------------------------------------------------- feature importance

    /**
     * Permutation importance: shuffle one column and see how much the score
     * drops. Port of sklearn.inspection.permutation_importance with the
     * settings WISP uses (n_repeats=10, random_state=0).
     *
     * @param {{predict: (X: any) => ArrayLike<number>}} model
     * @param {any} X
     * @param {ArrayLike<number>} y
     * @param {{repeats?: number, seed?: number, score?: Function, columns?: number[]}} [opts]
     */
    function permutationImportance(model, X, y, opts) {
        const options = opts || {};
        const repeats = options.repeats || 10;
        const score = options.score || ((yTrue, yPred) => regressionMetrics(yTrue, yPred).R2);
        const random = rng(options.seed === undefined ? 0 : options.seed);
        const columns = options.columns || Array.from({ length: X.cols }, (_, i) => i);

        const baseline = score(y, model.predict(X));
        const results = [];

        const scratch = { data: new Float64Array(X.data), rows: X.rows, cols: X.cols };
        const column = new Float64Array(X.rows);

        for (const j of columns) {
            const samples = [];
            for (let i = 0; i < X.rows; i++) column[i] = X.data[i * X.cols + j];

            for (let r = 0; r < repeats; r++) {
                const permuted = shuffle(Array.from({ length: X.rows }, (_, i) => i), random);
                for (let i = 0; i < X.rows; i++) scratch.data[i * X.cols + j] = column[permuted[i]];
                samples.push(baseline - score(y, model.predict(scratch)));
            }
            // restore
            for (let i = 0; i < X.rows; i++) scratch.data[i * X.cols + j] = column[i];

            const m = mean(samples);
            let variance = 0;
            for (const s of samples) variance += (s - m) * (s - m);
            results.push({
                feature: j,
                mean: m,
                std: Math.sqrt(samples.length ? variance / samples.length : 0),
                samples,
            });
        }
        return results;
    }

    WISP.ml = {
        zeros,
        fromRows,
        selectRows,
        selectValues,
        rng,
        shuffle,
        StandardScaler,
        trainTestSplit,
        kFold,
        mean,
        pearson,
        regressionMetrics,
        classificationMetrics,
        expandGrid,
        halvingRandomSearch,
        crossValScore,
        crossValMetrics,
        crossValClassificationMetrics,
        permutationImportance,
    };
})(self);
