/*
 * Compute worker (classic worker — importScripts is required for the vendored
 * Emscripten/UMD builds, which ES module workers cannot load).
 *
 * This file owns no algorithms. It supplies RDKit-backed adapters to the
 * shared modules and sequences the pipeline stages.
 *
 * Every stage is now real:
 *   ingest            src/shared/ingest.js
 *   standardization   src/shared/standardize.js  (subset — see its header)
 *   duplicate filter  src/shared/standardize.js
 *   featurization     src/shared/features.js, descriptors.js, gasteiger.js
 *   models            src/shared/trees.js, ml.js
 *   attributions      src/shared/attribution.js
 *   MMPs              src/shared/mmpdb.js
 *   delta analytics   src/shared/wisp.js
 */

/* global d3, initRDKitModule, WISP */

importScripts("../../vendor/d3.v7.min.js");
importScripts("../../vendor/RDKit_minimal.js");
importScripts("../shared/protocol.js");
importScripts("../shared/ingest.js");
importScripts("../shared/molblock.js");
importScripts("../shared/standardize.js");
importScripts("../shared/descriptor_data.js");
importScripts("../shared/gasteiger.js");
importScripts("../shared/descriptors.js");
importScripts("../shared/features.js");
importScripts("../shared/mmpdb.js");
importScripts("../shared/attribution.js");
importScripts("../shared/ml.js");
importScripts("../shared/trees.js");
importScripts("../shared/wisp.js");

const WASM_URL = new URL("../../vendor/RDKit_minimal.wasm", self.location.href).href;
const PREVIEW_ROWS = 12;

/** @type {any} */
let RDKit = null;

initRDKitModule({ locateFile: () => WASM_URL })
    .then((mod) => {
        RDKit = mod;
        self.postMessage({ type: WISP.RES.READY, version: mod.version() });
    })
    .catch((err) => {
        self.postMessage({
            type: WISP.RES.ERROR,
            fatal: true,
            message: "RDKit failed to initialise: " + (err && err.message ? err.message : err),
        });
    });

// ------------------------------------------------------- RDKit-backed hooks

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

/*
 * Parsed molecules are cached one deep.
 *
 * The descriptor block runs ~195 SMARTS queries per molecule, and each one
 * used to re-parse the structure: 216k parses for a 1109-molecule dataset,
 * which measured 14 seconds. Holding the most recent molecule turns that into
 * one parse per molecule.
 */
let cachedKey = null;
let cachedMol = null;

function releaseCached() {
    if (cachedMol && cachedMol.delete) cachedMol.delete();
    cachedKey = null;
    cachedMol = null;
}

/** Run `fn` with a parsed mol. The molecule stays cached for the next call. */
function withMol(input, fn) {
    if (!RDKit || !input) return null;
    try {
        if (cachedKey !== input) {
            releaseCached();
            const mol = RDKit.get_mol(input);
            if (!mol || !mol.is_valid()) {
                if (mol && mol.delete) mol.delete();
                return null;
            }
            cachedKey = input;
            cachedMol = mol;
        }
        return fn(cachedMol);
    } catch (err) {
        return null;
    }
}

/** Query molecules are reused across every molecule; parsing them is not free. */
const qmolCache = new Map();
function qmol(smarts) {
    let q = qmolCache.get(smarts);
    if (q === undefined) {
        q = RDKit.get_qmol(smarts);
        qmolCache.set(smarts, q);
    }
    return q;
}

/** Adapter handed to the shared modules so they never touch RDKit directly. */
const chem = {
    withMol,
    canonicalize: (smiles) => withMol(smiles, (m) => m.get_smiles()),
    heavyAtomCount: (smiles) => withMol(smiles, (m) => m.get_num_atoms()),
    smilesToMolblock: (smiles) => withMol(smiles, (m) => m.get_molblock()),
    molblockToSmiles: (molblock) => withMol(molblock, (m) => m.get_smiles()),

    /** Parsed CommonChem graph, used by the descriptor implementations. */
    molJson: (input) =>
        withMol(input, (m) => {
            try {
                return JSON.parse(m.get_json());
            } catch (err) {
                return null;
            }
        }),

    /** RDKit.js returns "{}" rather than "[]" when nothing matches. */
    matchSmarts: (input, smarts) =>
        withMol(input, (m) => {
            const q = qmol(smarts);
            if (!q) return [];
            try {
                const parsed = JSON.parse(m.get_substruct_matches(q));
                return Array.isArray(parsed) ? parsed : [];
            } catch (err) {
                return [];
            }
        }) || [],

    /** [[atomIndex, "(?)" | "(R)" | "(S)"], ...] */
    stereoTags: (input) =>
        withMol(input, (m) => {
            try {
                return JSON.parse(m.get_stereo_tags()).CIP_atoms || [];
            } catch (err) {
                return [];
            }
        }) || [],
};

const featureSet = WISP.features.make(chem);

/** Parsing the same candidate value repeatedly is the hottest ingest cost. */
const molCache = new Map();
const MOL_CACHE_LIMIT = 20000;

function isMolecule(value) {
    if (!value) return false;
    const cached = molCache.get(value);
    if (cached !== undefined) return cached;
    const atoms = chem.heavyAtomCount(value);
    const ok = Boolean(atoms && atoms > 0);
    if (molCache.size < MOL_CACHE_LIMIT) molCache.set(value, ok);
    return ok;
}

const ingestDeps = { molblockToSmiles: chem.molblockToSmiles };

// ---------------------------------------------------------------- requests

function guessColumns(payload) {
    const ing = WISP.ingest;
    const parsed = ing.parseDataset(payload.text, ingestDeps);
    if (!parsed.rows.length) throw new Error("No rows could be parsed from this file.");

    const { rows, columns, format } = parsed;
    const smilesColumns = ing.sniffSmilesColumns(rows, columns, isMolecule);
    const numericColumns = ing.sniffNumericColumns(rows, columns);
    const smilesCol = ing.defaultSmilesColumn(columns, smilesColumns);
    const targetCol = ing.defaultTargetColumn(columns, numericColumns, smilesCol);

    const validation =
        smilesCol && targetCol ? ing.validateSelection(rows, smilesCol, targetCol, isMolecule) : null;

    return {
        format,
        delimiter: parsed.delimiter,
        nRows: rows.length,
        failedRecords: parsed.failedRecords || 0,
        columns,
        smilesColumns,
        numericColumns,
        smilesCol,
        targetCol,
        validation,
        preview: { columns, rows: rows.slice(0, PREVIEW_ROWS) },
    };
}

function validateSelection(payload) {
    const ing = WISP.ingest;
    const parsed = ing.parseDataset(payload.text, ingestDeps);
    return ing.validateSelection(parsed.rows, payload.smilesCol, payload.targetCol, isMolecule);
}

// ------------------------------------------------------------ real stages

function report(id, stage, fraction) {
    self.postMessage({ id, type: WISP.RES.PROGRESS, stage, fraction });
}

function log(id, line, stream) {
    self.postMessage({ id, type: WISP.RES.LOG, line, stream: stream || "out" });
}

/**
 * Stage 1, for real: pull the selected columns, standardize, drop duplicates,
 * apply the row cap, and record heavy-atom counts.
 */
function buildDataset(id, rows, spec, rng) {
    const ing = WISP.ingest;
    const std = WISP.standardize;

    // --- select usable rows
    const raw = [];
    let skipped = 0;
    rows.forEach((row, index) => {
        const smiles = row[spec.smilesCol];
        const target = Number(row[spec.targetCol]);
        if (ing.isBlank(smiles) || !Number.isFinite(target)) {
            skipped++;
            return;
        }
        const idValue =
            spec.idCol && !ing.isBlank(row[spec.idCol]) ? String(row[spec.idCol]).trim() : String(index);
        raw.push({ id: idValue, input: String(smiles).trim(), target });
    });
    if (skipped) log(id, `${skipped} row(s) skipped (blank SMILES or non-numeric target)`);

    // --- standardize
    const standardized = [];
    /** @type {Record<string, number>} */
    const errors = {};
    let changed = 0;

    raw.forEach((entry, i) => {
        const result = std.standardize(entry.input, chem);
        if (!result.smiles) {
            errors[result.error] = (errors[result.error] || 0) + 1;
            return;
        }
        if (result.changed) changed++;
        standardized.push({ id: entry.id, smiles: result.smiles, target: entry.target });

        if (i % 250 === 0 && i > 0) {
            report(id, WISP.STAGES[0], 0.02 + 0.13 * (i / raw.length));
        }
    });

    log(id, `standardized ${standardized.length} of ${raw.length} molecule(s); ${changed} changed`);
    for (const [kind, count] of Object.entries(errors)) {
        log(id, `  ${count} rejected: ${kind}`);
    }

    // --- duplicate filtering
    const deduped = std.filterDuplicates(standardized, "smiles", "target");
    const s = deduped.stats;
    if (s.mergedGroups || s.droppedConflicting) {
        log(
            id,
            `duplicates: ${s.mergedGroups} group(s) collapsed, ` +
                `${s.droppedConflicting} group(s) dropped for conflicting targets ` +
                `(${s.droppedRows} row(s) removed)`
        );
    }

    // --- row cap
    const capped = ing.capRows(deduped.rows, ing.MAX_ROWS, rng);
    if (capped.downsampled) log(id, `WARNING: DOWNSAMPLE data to ${ing.MAX_ROWS} entries`);

    // --- heavy atom counts
    const mols = [];
    for (const entry of capped.rows) {
        const atoms = chem.heavyAtomCount(entry.smiles);
        if (atoms && atoms > 0) mols.push({ ...entry, atoms });
    }

    return {
        mols,
        standardization: {
            input: raw.length,
            skipped,
            standardized: standardized.length,
            changed,
            errors,
            duplicates: s,
            downsampled: capped.downsampled,
            final: mols.length,
        },
    };
}

/**
 * Stage 2a: compute the feature blocks and keep the matrices.
 * `wanted` names the blocks to build; computing all four when only two are
 * searched is pure waste.
 */
function computeFeatures(id, mols, wanted) {
    const smilesList = mols.map((m) => m.smiles);
    const out = {};

    for (const name of wanted) {
        const block = featureSet.blocks[name];
        if (!block) continue;
        const t0 = Date.now();
        const result = WISP.features.computeMatrix(smilesList, block.compute);
        const ms = Date.now() - t0;
        out[name] = {
            matrix: WISP.ml.fromRows(result.matrix),
            width: result.width,
            failed: result.failed,
        };
        log(id, `  ${name}: ${result.matrix.length} x ${result.width} (${ms} ms, ${result.failed.length} failed)`);
    }

    const names = featureSet.descriptorNames();
    if (names.length) {
        log(id, `  descriptor block exposes ${names.length} descriptors (Python used ~210)`);
    }
    return out;
}

/**
 * Stage 2b, for real: search models and features, pick by lowest MAE, refit,
 * and evaluate on the held-out fifth.
 *
 * Mirrors the fast_run path: regression searches HistGradientBoostingRegressor
 * over the RDK fingerprint and descriptor blocks, and classification is
 * hard-coded to a probability-returning random forest on Morgan, exactly as
 * get_and_train_class_model is.
 *
 * The StandardScaler of Python's pipeline is skipped. It cannot change a
 * tree's splits — they depend only on the order of values, which scaling
 * preserves — so it would be 2048 columns of arithmetic for an identical
 * model.
 */
function trainModel(id, mols, featureBlocks, taskType) {
    const ml = WISP.ml;
    const y = Float64Array.from(mols.map((m) => m.target));
    const split = ml.trainTestSplit(mols.length, 6);

    const results = [];
    let best = null;

    if (taskType === "classification") {
        const name = "Morgan_Fingerprint 2048Bit 2rad";
        const block = featureBlocks[name];
        const make = () => new WISP.trees.RandomForest({ nEstimators: 100, seed: 42, classifier: true });
        const metrics = ml.crossValMetrics(make, {}, ml.selectRows(block.matrix, split.train), ml.selectValues(y, split.train), { folds: 5, seed: 42 });
        results.push({ model: "ProbabilisticRandomForest", feature: name, params: {}, ...metrics });
        best = { model: "ProbabilisticRandomForest", feature: name, params: {}, make, metrics };
    } else {
        // PARAM_GRID["HistGradientBoostingRegressor"] from ml_helper.py
        const grid = { learningRate: [0.01, 0.05, 0.1], maxDepth: [3, 5, 7, 64] };
        const make = (params) =>
            new WISP.trees.HistGradientBoostingRegressor(Object.assign({ seed: 42 }, params));

        for (const name of ["RDK_Fingerprint", "descriptors"]) {
            const block = featureBlocks[name];
            if (!block || !block.width) continue;

            const Xtrain = ml.selectRows(block.matrix, split.train);
            const ytrain = ml.selectValues(y, split.train);

            const t0 = Date.now();
            const found = ml.halvingRandomSearch(make, grid, Xtrain, ytrain, {
                score: (yTrue, yPred) => -ml.regressionMetrics(yTrue, yPred).mae,
                folds: 3,
                factor: 3,
                seed: 42,
            });
            const metrics = ml.crossValMetrics(make, found.params, Xtrain, ytrain, { folds: 5, seed: 42 });
            log(
                id,
                `  HistGradientBoostingRegressor on ${name}: ` +
                    `MAE ${metrics.mae.toFixed(3)} ` +
                    `(lr=${found.params.learningRate}, depth=${found.params.maxDepth}, ` +
                    `${((Date.now() - t0) / 1000).toFixed(1)}s)`
            );

            const row = {
                model: "HistGradientBoostingRegressor",
                feature: name,
                params: found.params,
                ...metrics,
            };
            results.push(row);
            if (!best || metrics.mae < best.metrics.mae) {
                best = { model: row.model, feature: name, params: found.params, make, metrics };
            }
        }
    }

    if (!best) throw new Error("No feature block could be used to train a model.");

    // Refit on the whole training set and score the held-out fifth.
    const block = featureBlocks[best.feature];
    const model = best.make(best.params);
    model.fit(ml.selectRows(block.matrix, split.train), ml.selectValues(y, split.train));

    const Xtest = ml.selectRows(block.matrix, split.test);
    const yTest = ml.selectValues(y, split.test);
    const predicted = model.predict(Xtest);

    let evaluation;
    if (taskType === "classification") {
        const labels = model.predictClasses(Xtest);
        const m = ml.classificationMetrics(yTest, labels);
        evaluation = {
            taskType,
            points: Array.from(predicted, (p, i) => ({ experimental: yTest[i], predicted: p })),
            metrics: { r2: NaN, R2: NaN, mae: NaN, rmse: NaN },
            classification: m,
        };
        log(id, `Performance on test set: accuracy ${m.accuracy.toFixed(3)}, F1 ${m.f1.toFixed(3)}`);
    } else {
        const m = ml.regressionMetrics(yTest, predicted);
        evaluation = {
            taskType,
            points: Array.from(predicted, (p, i) => ({ experimental: yTest[i], predicted: p })),
            metrics: m,
        };
        log(
            id,
            `Performance on test set (r2, R2, MAE, RMSE, max, MSE): ` +
                `${m.r2.toFixed(3)} ; ${m.R2.toFixed(3)} ; ${m.mae.toFixed(3)} ; ` +
                `${m.rmse.toFixed(3)} ; ${m.maxError.toFixed(3)} ; ${m.mse.toFixed(3)}`
        );
    }

    return { results, best, model, split, y, evaluation };
}

/**
 * Permutation importance over the descriptor block, which is the only one
 * whose columns have names a human can read. Matches
 * _save_feature_importance_plot / _train_interp_model_and_save_plot: Python
 * also interprets a descriptor model rather than the fingerprint one.
 */
function computeImportance(id, featureBlocks, trained, taskType) {
    const ml = WISP.ml;
    const block = featureBlocks.descriptors;
    const names = featureSet.descriptorNames();
    if (!block || !block.width || !names.length) return [];

    const Xtrain = ml.selectRows(block.matrix, trained.split.train);
    const ytrain = ml.selectValues(trained.y, trained.split.train);

    const interp =
        taskType === "classification"
            ? new WISP.trees.RandomForest({ nEstimators: 60, seed: 42, classifier: true })
            : new WISP.trees.HistGradientBoostingRegressor({ seed: 42 });
    interp.fit(Xtrain, ytrain);

    const t0 = Date.now();
    const importance = ml.permutationImportance(interp, Xtrain, ytrain, { repeats: 10, seed: 0 });
    importance.sort((a, b) => b.mean - a.mean);

    log(id, `permutation importance over ${names.length} descriptors (${((Date.now() - t0) / 1000).toFixed(1)}s)`);
    for (const entry of importance.slice(0, 10)) {
        log(id, `  ${names[entry.feature]}  ${entry.mean.toFixed(4)}`);
    }

    return importance.slice(0, 10).map((entry) => ({
        name: names[entry.feature] || `feature_${entry.feature}`,
        mean: entry.mean,
        std: entry.std,
        samples: entry.samples,
    }));
}

/**
 * Predict for arbitrary SMILES with the trained model, batched.
 *
 * The attributor asks for tens of thousands of mutants at once, and a
 * 2048-wide fingerprint matrix over all of them would be most of a gigabyte,
 * so featurisation and prediction run in slices. Molecules that fail to
 * featurise are simply absent from the result, which the attributor reads as
 * "no usable mutant here".
 *
 * @param {any} trained output of trainModel
 * @param {(n: number) => void} [onPredicted]
 * @returns {(smilesList: string[]) => Map<string, number>}
 */
function makeSmilesPredictor(trained, onPredicted) {
    const block = featureSet.blocks[trained.best.feature];
    const BATCH = 1000;

    return (smilesList) => {
        /** @type {Map<string, number>} */
        const out = new Map();

        for (let start = 0; start < smilesList.length; start += BATCH) {
            const slice = smilesList.slice(start, start + BATCH);
            const rows = [];
            const keep = [];

            for (const smiles of slice) {
                const row = block.compute(smiles);
                if (row) {
                    rows.push(row);
                    keep.push(smiles);
                }
            }
            if (!rows.length) continue;

            const predictions = trained.model.predict(WISP.ml.fromRows(rows));
            keep.forEach((smiles, i) => out.set(smiles, predictions[i]));
            if (onPredicted) onPredicted(keep.length);
        }
        return out;
    };
}

// ------------------------------------------------------------- delegation

let delegateSeq = 0;
/** @type {Map<number, {resolve: Function, reject: Function}>} */
const pendingDelegations = new Map();

/**
 * Ask the main thread to run something on the *other* pool workers.
 *
 * A job holds one worker for its entire life, so the idle workers are
 * unreachable from here without going through the thread that owns them.
 * Resolves to null when nothing was free to help, which callers treat as
 * "do it locally".
 *
 * @param {any} payload
 * @returns {Promise<any>}
 */
function delegate(payload) {
    const requestId = ++delegateSeq;
    return new Promise((resolve, reject) => {
        pendingDelegations.set(requestId, { resolve, reject });
        self.postMessage({ type: WISP.RES.DELEGATE, requestId, payload });
    });
}

/**
 * Attribute one slice of molecules with a model that was trained elsewhere.
 * This is what the idle workers run.
 */
function attributeSlice(payload) {
    const model = WISP.trees.deserializeModel(payload.model);
    const block = featureSet.blocks[payload.featureName];
    if (!block) throw new Error("Unknown feature block: " + payload.featureName);

    const BATCH = 1000;
    const predict = (smilesList) => {
        /** @type {Map<string, number>} */
        const out = new Map();
        for (let start = 0; start < smilesList.length; start += BATCH) {
            const slice = smilesList.slice(start, start + BATCH);
            const rows = [];
            const keep = [];
            for (const smiles of slice) {
                const row = block.compute(smiles);
                if (row) {
                    rows.push(row);
                    keep.push(smiles);
                }
            }
            if (!rows.length) continue;
            const predictions = model.predict(WISP.ml.fromRows(rows));
            keep.forEach((smiles, i) => out.set(smiles, predictions[i]));
        }
        return out;
    };

    const attributions = WISP.attribution.attributeMolecules(payload.molecules, chem, predict, {
        chunkSize: 128,
    });
    // Float64Array survives structured clone; plain arrays keep it simple.
    return attributions.map((row) => Array.from(row));
}

/**
 * The WISP question: does the attribution explain what the model predicts?
 *
 * Resolves which atoms each pair actually differs in, then hands the pure
 * arithmetic to src/shared/wisp.js. Everything chemical happens here; nothing
 * chemical happens there.
 *
 * @param {number} id job id, for logging
 * @param {any} ctx pairs, heatmaps, mols, trained, targetById, predictionById
 */
function runAnalytics(id, ctx) {
    const empty = {
        taskType: ctx.taskType,
        nMolecules: ctx.mols.length,
        nPairs: 0,
        available: false,
        reason: "",
    };

    if (!ctx.heatmaps.length) {
        empty.reason = "atom attributions were skipped, so there is nothing to compare";
        return empty;
    }
    if (!ctx.pairs.length) {
        empty.reason = "no matched molecular pairs were found in this dataset";
        return empty;
    }

    const attributions = new Map(ctx.heatmaps.map((h) => [h.id, h.attributions]));
    const testIds = new Set(ctx.trained.split.test.map((row) => ctx.mols[row].id));

    // Which atoms differ between the two molecules of each pair. This is the
    // one genuinely chemical step: the constant SMILES is matched back onto
    // both sides, and whatever it does not cover is the variable part.
    let unresolved = 0;
    const resolved = [];
    for (const pair of ctx.pairs) {
        const idx = WISP.mmpdb.resolvePairIndices(pair.smiles1, pair.smiles2, pair.constant, chem);
        if (!idx.first.matched || !idx.second.matched) {
            unresolved++;
            continue;
        }
        resolved.push({
            id1: pair.id1,
            id2: pair.id2,
            smiles1: pair.smiles1,
            smiles2: pair.smiles2,
            transformation: pair.transformation,
            variable1: idx.first.variable,
            constant1: idx.first.constant,
            variable2: idx.second.variable,
            constant2: idx.second.constant,
        });
    }
    if (unresolved) {
        log(id, `${unresolved} pair(s) had no usable constant match and were left out`, "err");
    }

    const analysis = WISP.wisp.analyse(resolved, {
        attributions,
        predictions: ctx.predictionById,
        targets: ctx.targetById,
        testIds,
    });

    const pct = (v) => (Number.isFinite(v) ? (v * 100).toFixed(1) + "%" : "n/a");
    const num = (v) => (Number.isFinite(v) ? v.toFixed(3) : "n/a");
    log(
        id,
        `training (${analysis.training.nPairs} pairs): ` +
            `r2 whole ${num(analysis.training.r2.predictionWhole)}, ` +
            `r2 fragment ${num(analysis.training.r2.predictionFragment)}, ` +
            `sign accuracy ${pct(analysis.training.accuracy.whole)}`
    );
    log(
        id,
        `test (${analysis.test.nPairs} pairs): ` +
            `r2 whole ${num(analysis.test.r2.predictionWhole)}, ` +
            `r2 fragment ${num(analysis.test.r2.predictionFragment)}, ` +
            `sign accuracy ${pct(analysis.test.accuracy.whole)}`
    );

    return {
        taskType: ctx.taskType,
        nMolecules: ctx.mols.length,
        nPairs: analysis.rows.length,
        nMixed: analysis.nMixed,
        nUnresolved: unresolved,
        available: true,
        training: analysis.training,
        test: analysis.test,
        all: analysis.all,
        // The per-pair deltas, for the scatter plots.
        rows: analysis.rows,
    };
}

// --------------------------------------------------------------- pipeline

async function runJob(id, payload) {
    const t0 = Date.now();
    const ing = WISP.ingest;
    const { text, spec } = payload;
    // Seeded from the request so capRows subsamples an oversized dataset the
    // same way every time the same file is submitted.
    const rng = ing.mulberry32(ing.hashString(spec.smilesCol + spec.targetCol + text.length));

    const parsed = ing.parseDataset(text, ingestDeps);
    const stages = WISP.STAGES;
    const ended = (name) => `Ending step: ${name}`;

    // ---- stage 1: standardization (REAL)
    report(id, stages[0], 0.02);
    log(id, `Starting step: ${stages[0]}`);
    const built = buildDataset(id, parsed.rows, spec, rng);
    const mols = built.mols;
    if (!mols.length) {
        throw new Error("No molecules survived standardization with a numeric target.");
    }
    log(id, "NOTE: canonical tautomerization is not applied (see ROADMAP 7.1)");
    log(id, ended(stages[0]));

    const taskType = ing.detectTaskType(mols.map((m) => m.target));
    log(id, `Task type: ${taskType}`);
    log(id, `${mols.length} molecule(s) retained`);

    // ---- stage 2: features and model training (REAL)
    report(id, stages[1], 0.2);
    log(id, `Starting step: ${stages[1]}`);
    log(id, "Computing feature blocks:");

    const wanted =
        taskType === "classification"
            ? ["Morgan_Fingerprint 2048Bit 2rad", "descriptors"]
            : ["RDK_Fingerprint", "descriptors"];
    const featureBlocks = computeFeatures(id, mols, wanted);

    report(id, stages[1], 0.3);
    log(id, "Searching models:");
    const trained = trainModel(id, mols, featureBlocks, taskType);
    const gridSearch = trained.results;
    const evaluation = trained.evaluation;

    log(id, `Best Model: ${trained.best.model}`);
    log(id, `With a MAE of: ${trained.best.metrics.mae.toFixed(4)}`);
    log(id, `Feature: ${trained.best.feature}`);
    log(id, ended(stages[1]));

    const featureInfo = {};
    for (const [name, block] of Object.entries(featureBlocks)) {
        featureInfo[name] = { width: block.width, failed: block.failed.length };
    }

    // ---- stage 3: atom attributions (REAL — src/shared/attribution.js)
    report(id, stages[2], 0.45);
    log(id, `Starting step: ${stages[2]}`);
    let heatmaps;

    if (spec.skipAtomAttributions) {
        log(id, "Skipping Atom Attributions");
        heatmaps = mols.map((m) => ({ id: m.id, smiles: m.smiles, attributions: new Array(m.atoms).fill(0) }));
    } else {
        const totalAtoms = mols.reduce((sum, m) => sum + m.atoms, 0);
        log(id, `${mols.length} molecules, ${totalAtoms} heavy atoms`);
        log(id, `up to ~${totalAtoms * 11} mutant predictions`);

        const attrStart = Date.now();
        const slim = mols.map((m) => ({ smiles: m.smiles, atoms: m.atoms }));
        let attributions = null;

        // Prefer the idle pool workers: this stage dominates the runtime and
        // splits cleanly by molecule.
        try {
            const delegated = await delegate({
                kind: "attribute",
                model: WISP.trees.serializeModel(trained.model),
                featureName: trained.best.feature,
                molecules: slim,
            });
            if (delegated && delegated.attributions) {
                attributions = delegated.attributions.map((row) => Float64Array.from(row));
                log(id, `attributed across ${delegated.workers} worker(s)`);
            }
        } catch (err) {
            log(id, `parallel attribution unavailable (${err.message}); running locally`, "out");
        }

        let predicted = 0;
        if (!attributions) {
            const predictSmiles = makeSmilesPredictor(trained, (n) => {
                predicted += n;
            });
            attributions = WISP.attribution.attributeMolecules(slim, chem, predictSmiles, {
                chunkSize: 128,
                onProgress: (done, total) =>
                    report(id, stages[2], 0.45 + 0.18 * (done / Math.max(1, total))),
            });
        }

        const normalized = WISP.attribution.normalizeByGlobalStd(attributions);
        log(
            id,
            `attributions in ${((Date.now() - attrStart) / 1000).toFixed(1)}s` +
                (predicted ? ` (${predicted} predictions)` : "") +
                `; normalised by sigma = ${normalized.std.toFixed(4)}`
        );

        heatmaps = mols.map((m, i) => ({
            id: m.id,
            smiles: m.smiles,
            attributions: Array.from(normalized.attributions[i]),
        }));
    }
    log(id, ended(stages[2]));

    // ---- stage 4: heatmaps (rendered lazily on the main thread)
    report(id, stages[3], 0.65);
    log(id, `Starting step: ${stages[3]}`);
    log(id, `${heatmaps.length} heatmap(s) will be rendered on demand`);
    log(id, ended(stages[3]));

    // ---- stage 5: MMPs (REAL — src/shared/mmpdb.js)
    report(id, stages[4], 0.8);
    log(id, `Starting step: ${stages[4]}`);
    const mmpStart = Date.now();

    const allPairs = WISP.mmpdb.run(
        mols.map((m) => ({ id: m.id, smiles: m.smiles })),
        chem,
        { fragment: { numCuts: 1 }, index: { maxVariableRatio: 0.2 } },
        (done, total) => report(id, stages[4], 0.8 + 0.08 * (done / Math.max(1, total)))
    );

    // create_MMPs.py keeps one row per compound pair: the largest constant,
    // i.e. the smallest transformation.
    const pairs = WISP.mmpdb.keepLargestConstant(allPairs, chem);
    log(
        id,
        `${allPairs.length} pair(s) from mmpdb; ` +
            `${pairs.length} after keeping the largest constant per compound pair ` +
            `(${((Date.now() - mmpStart) / 1000).toFixed(2)}s)`
    );

    const targetById = new Map(mols.map((m) => [m.id, m.target]));
    const mmpOverview = pairs
        .map((p) => ({
            rule: p.transformation,
            // Sign convention of the Python MMP overview endpoint: target_2 - target_1.
            targetDiff: targetById.get(p.id2) - targetById.get(p.id1),
            smiles1: p.smiles1,
            smiles2: p.smiles2,
        }))
        .filter((row) => Number.isFinite(row.targetDiff));
    log(id, ended(stages[4]));

    // ---- stage 6: predict on MMPs and run the delta analytics (REAL)
    report(id, stages[5], 0.92);
    log(id, `Starting step: ${stages[5]}`);
    const wispStart = Date.now();

    // add_predictions: the model's own view of each member of a pair. These
    // are dataset molecules, so one batched pass covers every pair.
    const pairIds = new Set();
    for (const p of pairs) {
        pairIds.add(p.id1);
        pairIds.add(p.id2);
    }
    const pairMols = mols.filter((m) => pairIds.has(m.id));
    const predictSmilesForPairs = makeSmilesPredictor(trained, () => {});
    const predictedBySmiles = predictSmilesForPairs(pairMols.map((m) => m.smiles));
    const predictionById = new Map();
    for (const m of pairMols) {
        const value = predictedBySmiles.get(m.smiles);
        if (value !== undefined) predictionById.set(m.id, value);
    }
    log(id, `${predictionById.size} prediction(s) over ${pairs.length} pair(s)`);

    const wispSummary = runAnalytics(id, {
        pairs,
        heatmaps,
        mols,
        trained,
        targetById,
        predictionById,
        taskType,
    });
    log(
        id,
        `delta analytics over ${wispSummary.nPairs} pair(s) ` +
            `(${((Date.now() - wispStart) / 1000).toFixed(2)}s)`
    );
    log(id, ended(stages[5]));

    const featureImportance = computeImportance(id, featureBlocks, trained, taskType);

    report(id, "done", 1);
    log(id, `WISP done in ${((Date.now() - t0) / 1000).toFixed(2)}s`);

    return {
        taskType,
        nMolecules: mols.length,
        standardization: built.standardization,
        featureInfo,
        gridSearch,
        evaluation,
        heatmaps,
        mmpOverview,
        mmpPairs: pairs,
        featureImportance,
        wispSummary,
    };
}

// ---------------------------------------------------------------- dispatch

self.onmessage = async (ev) => {
    const data = ev.data || {};

    // A reply to something this worker delegated; not a request.
    //
    // The truthiness check matters: ordinary requests carry no `type`, so if
    // WISP.DELEGATE_RESULT were ever undefined this guard would match every
    // message and the worker would answer none of them. A stale cached copy of
    // protocol.js did exactly that.
    if (data.type && data.type === WISP.DELEGATE_RESULT) {
        const pending = pendingDelegations.get(data.requestId);
        if (pending) {
            pendingDelegations.delete(data.requestId);
            if (data.error) pending.reject(new Error(data.error));
            else pending.resolve(data.payload);
        }
        return;
    }

    const { id, kind, payload } = data;
    try {
        if (!RDKit) throw new Error("RDKit is not ready yet.");

        let result;
        if (kind === WISP.REQ.PING) {
            result = { version: RDKit.version() };
        } else if (kind === WISP.REQ.GUESS_COLUMNS) {
            result = guessColumns(payload);
        } else if (kind === WISP.REQ.VALIDATE_SELECTION) {
            result = validateSelection(payload);
        } else if (kind === WISP.REQ.ATTRIBUTE) {
            result = attributeSlice(payload);
        } else if (kind === WISP.REQ.RUN_JOB) {
            result = await runJob(id, payload);
        } else {
            throw new Error("Unknown request kind: " + kind);
        }

        self.postMessage({ id, type: WISP.RES.RESULT, payload: result });
    } catch (err) {
        self.postMessage({
            id,
            type: WISP.RES.ERROR,
            message: err && err.message ? err.message : String(err),
        });
    }
};
