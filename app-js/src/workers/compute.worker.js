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
importScripts("../shared/mpnn.js");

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

/**
 * SMILES -> molecular graph for the D-MPNN, memoised.
 *
 * Attribution asks for tens of thousands of mutants, many of them repeats,
 * and parsing dominates the cost if each one is rebuilt.
 * @type {Map<string, any>}
 */
const graphCache = new Map();
const GRAPH_CACHE_LIMIT = 200000;

function graphFor(smiles) {
    const hit = graphCache.get(smiles);
    if (hit !== undefined) return hit;
    let graph = null;
    const doc = chem.molJson(smiles);
    if (doc) {
        const read = WISP.mpnn.readMolecule(doc);
        if (read && read.atoms.length) graph = WISP.mpnn.molGraph(read);
    }
    if (graphCache.size > GRAPH_CACHE_LIMIT) graphCache.clear();
    graphCache.set(smiles, graph);
    return graph;
}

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
/**
 * The D-MPNN settings this app trains with.
 *
 * chemprop's own defaults are d_h 300 over 50 epochs, which measured here is
 * about 7.5 minutes for a single fit on delaney — and the search
 * cross-validates. Everything structural is still chemprop's: depth 3, bond
 * messages, mean aggregation, batch norm, Adam under the Noam-like schedule.
 * What is cut is the size.
 *
 * Width 64 with 45 epochs was chosen over 128 with 30 by measurement, not
 * taste: on 900 delaney molecules with a fixed split, over six seeds, the two
 * score 0.664 and 0.661 mean test MAE — indistinguishable — and the narrow
 * one takes half the time. Cost scales with the square of the width, so
 * halving it pays for the extra epochs with change to spare.
 *
 * Do not read single runs of this model. Between seed groups the *same*
 * configuration swung from 0.637 to 0.686, which is wider than any difference
 * between the configurations tried. Several promising-looking wins during the
 * sweep were that noise.
 *
 * Batch size stays at 64. At 32 the mean MAE fell apart (0.80), because the
 * batch is sharded across gradient workers and a 4-molecule shard is not
 * enough for batch normalisation.
 */
const GNN_OPTS = {
    hidden: 64,
    ffnHidden: 64,
    depth: 3,
    epochs: 45,
    batchSize: 64,
    warmupEpochs: 1,
    seed: 6,
};

/**
 * How many gradient workers to train the graph network across.
 *
 * Nested workers are supported, so the job worker owns its own small pool
 * rather than borrowing the attribution pool through the main thread. One core
 * is left for this worker itself and one for the page.
 */
const GRAD_WORKERS = Math.max(1, Math.min(8, (self.navigator.hardwareConcurrency || 4) - 2));

const GRAD_WORKER_URL = new URL("./grad.worker.js", self.location.href).href;

/**
 * A handle on one gradient worker: send a message, get the matching reply.
 * Requests are tagged because several steps can be in flight across workers.
 */
function spawnGradWorker(graphs, targets, opts) {
    const worker = new Worker(GRAD_WORKER_URL);
    let seq = 0;
    /** @type {Map<number, Function>} */
    const pending = new Map();

    worker.onmessage = (ev) => {
        const resolve = pending.get(ev.data.id);
        if (resolve) {
            pending.delete(ev.data.id);
            resolve(ev.data);
        }
    };

    const send = (message, transfer) =>
        new Promise((resolve) => {
            const id = ++seq;
            pending.set(id, resolve);
            worker.postMessage(Object.assign({ id }, message), transfer || []);
        });

    return {
        ready: send({ type: "init", graphs, targets, opts }),
        setTargets: (targets) => send({ type: "targets", targets }),
        step: (payload) => send(Object.assign({ type: "step" }, payload)),
        predict: (payload) => send(Object.assign({ type: "predict" }, payload)).then((r) => r.predictions),
        terminate: () => worker.terminate(),
    };
}

/**
 * Train a D-MPNN on pre-built graphs, skipping any that failed to parse.
 *
 * Training is spread across gradient workers when there is enough work to pay
 * for the split; below that the messages cost more than they save.
 */
async function trainGnn(graphs, targets, onEpoch) {
    const keptGraphs = [];
    const keptTargets = [];
    graphs.forEach((g, i) => {
        if (g) {
            keptGraphs.push(g);
            keptTargets.push(targets[i]);
        }
    });
    if (keptGraphs.length < 10) return null;

    const opts = Object.assign({}, GNN_OPTS, { onEpoch: onEpoch || null });
    if (GRAD_WORKERS < 2 || keptGraphs.length < 64) {
        return WISP.mpnn.train(keptGraphs, keptTargets, opts);
    }

    const targetArray = Float64Array.from(keptTargets);
    const workers = [];
    try {
        for (let i = 0; i < GRAD_WORKERS; i++) {
            workers.push(spawnGradWorker(keptGraphs, targetArray, GNN_OPTS));
        }
        await Promise.all(workers.map((w) => w.ready));
        return await WISP.mpnn.trainParallel(keptGraphs, keptTargets, opts, workers);
    } catch (err) {
        // A browser that refuses nested workers should still train, just slowly.
        return WISP.mpnn.train(keptGraphs, keptTargets, opts);
    } finally {
        for (const w of workers) w.terminate();
    }
}

/**
 * Cross-validated MAE for the graph network, on the same folds the tree
 * models are scored over, so the comparison means something.
 *
 * Three folds rather than five: at five this alone would outlast the rest of
 * the job several times over, and the number is only used to rank candidates.
 */
async function crossValidateGnn(id, mols, trainIdx, y, folds) {
    const nFolds = folds === undefined ? 3 : folds;
    const graphs = trainIdx.map((i) => graphFor(mols[i].smiles));
    const targets = trainIdx.map((i) => y[i]);
    if (graphs.filter(Boolean).length < 30) return null;

    const rng = WISP.ingest.mulberry32(42);
    const order = Array.from(graphs.keys());
    for (let i = order.length - 1; i > 0; i--) {
        const j = Math.floor(rng() * (i + 1));
        [order[i], order[j]] = [order[j], order[i]];
    }

    const preds = [];
    const truth = [];
    for (let f = 0; f < nFolds; f++) {
        const testIdx = order.filter((_, k) => k % nFolds === f);
        const fitIdx = order.filter((_, k) => k % nFolds !== f);
        const model = await trainGnn(
            fitIdx.map((i) => graphs[i]),
            fitIdx.map((i) => targets[i])
        );
        if (!model) return null;
        const foldGraphs = testIdx.map((i) => graphs[i]).filter(Boolean);
        const foldTruth = testIdx.filter((i) => graphs[i]).map((i) => targets[i]);
        const out = model.predictGraphs(foldGraphs);
        for (let k = 0; k < out.length; k++) {
            preds.push(out[k]);
            truth.push(foldTruth[k]);
        }
        report(id, WISP.STAGES[1], 0.2 + 0.08 * ((f + 1) / nFolds));
    }
    return WISP.ml.regressionMetrics(Float64Array.from(truth), Float64Array.from(preds));
}

async function trainModel(id, mols, featureBlocks, taskType, spec) {
    const ml = WISP.ml;
    const y = Float64Array.from(mols.map((m) => m.target));
    const split = ml.trainTestSplit(mols.length, 6);

    const results = [];
    let best = null;

    if (taskType === "classification") {
        const name = "Morgan_Fingerprint 2048Bit 2rad";
        const block = featureBlocks[name];
        if (block && block.width) {
            const classes = Array.from(new Set(Array.from(y))).sort((a, b) => a - b);
            const make = () =>
                new WISP.trees.RandomForest({ nEstimators: 100, seed: 42, classifier: true, classes });
            const metrics = ml.crossValClassificationMetrics(
                make,
                {},
                ml.selectRows(block.matrix, split.train),
                ml.selectValues(y, split.train),
                { folds: 5, seed: 42 }
            );
            results.push({ model: "ProbabilisticRandomForest", feature: name, params: {}, ...metrics });
            best = { model: "ProbabilisticRandomForest", feature: name, params: {}, make, metrics, kind: "tree" };
        }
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
                best = { model: row.model, feature: name, params: found.params, make, metrics, kind: "tree" };
            }
        }

        // The graph network competes on the same terms: cross-validated MAE
        // on the training split, lowest wins. chemprop.py only ever builds one
        // for regression, so neither does this.
        if (!spec || spec.useGnn !== false) {
            const t0 = Date.now();
            const gnnMetrics = await crossValidateGnn(id, mols, split.train, y);
            if (gnnMetrics) {
                results.push({ model: "D-MPNN", feature: "molecular graph", params: GNN_OPTS, ...gnnMetrics });
                log(
                    id,
                    `  D-MPNN on the molecular graph: MAE ${gnnMetrics.mae.toFixed(3)} ` +
                        `(${((Date.now() - t0) / 1000).toFixed(1)}s)`
                );
                if (!best || gnnMetrics.mae < best.metrics.mae) {
                    best = {
                        model: "D-MPNN",
                        feature: "molecular graph",
                        params: GNN_OPTS,
                        metrics: gnnMetrics,
                        kind: "gnn",
                    };
                }
            }
        }
    }

    if (!best) throw new Error("No feature block could be used to train a model.");

    // Refit on the whole training set and score the held-out fifth.
    const yTest = ml.selectValues(y, split.test);
    let model;
    let predicted;
    let Xtest = null;
    if (best.kind === "gnn") {
        log(id, `Refitting the D-MPNN on the full training split`);
        model = await trainGnn(
            split.train.map((i) => graphFor(mols[i].smiles)),
            split.train.map((i) => y[i]),
            (e, total) => report(id, WISP.STAGES[1], 0.3 + 0.1 * (e / total))
        );
        predicted = model.predictGraphs(split.test.map((i) => graphFor(mols[i].smiles)));
    } else {
        const block = featureBlocks[best.feature];
        Xtest = ml.selectRows(block.matrix, split.test);
        model = best.make(best.params);
        model.fit(ml.selectRows(block.matrix, split.train), ml.selectValues(y, split.train));
        predicted = model.predict(Xtest);
    }
    // Carry the molecule along with each point so the evaluation plot can show
    // which one a dot is, the way the MMP chart does.
    const testMols = split.test.map((row) => mols[row]);

    let evaluation;
    if (taskType === "classification") {
        const labels = model.predictClasses(Xtest);
        const m = ml.classificationMetrics(yTest, labels);
        evaluation = {
            taskType,
            points: Array.from(predicted, (p, i) => ({
                experimental: yTest[i],
                predicted: p,
                id: testMols[i] && testMols[i].id,
                smiles: testMols[i] && testMols[i].smiles,
            })),
            metrics: { r2: NaN, R2: NaN, mae: NaN, rmse: NaN },
            classification: m,
        };
        log(id, `Performance on test set: accuracy ${m.accuracy.toFixed(3)}, F1 ${m.f1.toFixed(3)}`);
    } else {
        const m = ml.regressionMetrics(yTest, predicted);
        evaluation = {
            taskType,
            points: Array.from(predicted, (p, i) => ({
                experimental: yTest[i],
                predicted: p,
                id: testMols[i] && testMols[i].id,
                smiles: testMols[i] && testMols[i].smiles,
            })),
            metrics: m,
        };
        log(
            id,
            `Performance on test set (r2, R2, MAE, RMSE, max, MSE): ` +
                `${m.r2.toFixed(3)} ; ${m.R2.toFixed(3)} ; ${m.mae.toFixed(3)} ; ` +
                `${m.rmse.toFixed(3)} ; ${m.maxError.toFixed(3)} ; ${m.mse.toFixed(3)}`
        );
    }

    return { results, best, model, split, y, evaluation, kind: best.kind };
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

    const classes =
        taskType === "classification"
            ? Array.from(new Set(Array.from(trained.y))).sort((a, b) => a - b)
            : null;
    const interp =
        taskType === "classification"
            ? new WISP.trees.RandomForest({ nEstimators: 60, seed: 42, classifier: true, classes })
            : new WISP.trees.HistGradientBoostingRegressor({ seed: 42 });
    interp.fit(Xtrain, ytrain);

    const t0 = Date.now();
    // Score classification importance with negative Brier score on the
    // predicted positive-class probabilities rather than hard-thresholded
    // accuracy: a 60-tree forest evaluated on training data rarely flips across
    // 0.5 from permuting one correlated descriptor, which collapses accuracy
    // importance to 0.0000 for every feature.
    const posClass = interp.classes ? interp.classes[1] : 1;
    const importanceOpts =
        taskType === "classification"
            ? {
                  repeats: 10,
                  seed: 0,
                  score: (yTrue, yPred) => {
                      let sq = 0;
                      for (let i = 0; i < yTrue.length; i++) {
                          const target = yTrue[i] === posClass ? 1 : 0;
                          const d = target - yPred[i];
                          sq += d * d;
                      }
                      return yTrue.length ? -sq / yTrue.length : 0;
                  },
              }
            : { repeats: 10, seed: 0 };
    const importance = ml.permutationImportance(interp, Xtrain, ytrain, importanceOpts);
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
    const BATCH = 1000;

    // The graph network takes molecules, not feature rows, so it needs its own
    // path — but the same signature, which is the whole point: attribution
    // mutates atoms and asks for predictions, and does not care what is
    // answering.
    if (trained.kind === "gnn") {
        return (smilesList) => {
            /** @type {Map<string, number>} */
            const out = new Map();
            for (let start = 0; start < smilesList.length; start += BATCH) {
                const slice = smilesList.slice(start, start + BATCH);
                const graphs = [];
                const keep = [];
                for (const smiles of slice) {
                    const graph = graphFor(smiles);
                    if (graph) {
                        graphs.push(graph);
                        keep.push(smiles);
                    }
                }
                if (!graphs.length) continue;
                const predictions = trained.model.predictGraphs(graphs);
                keep.forEach((smiles, i) => out.set(smiles, predictions[i]));
                if (onPredicted) onPredicted(keep.length);
            }
            return out;
        };
    }

    const block = featureSet.blocks[trained.best.feature];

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

// ------------------------------------------------------- on-demand work

/**
 * Attribute one slice of molecules with a model that was trained elsewhere.
 * This is what the idle workers run.
 */
function attributeSlice(payload) {
    const BATCH = 1000;
    let predict;

    if (payload.kind === "gnn") {
        const model = WISP.mpnn.deserializeModel(payload.model);
        predict = (smilesList) => {
            /** @type {Map<string, number>} */
            const out = new Map();
            for (let start = 0; start < smilesList.length; start += BATCH) {
                const slice = smilesList.slice(start, start + BATCH);
                const graphs = [];
                const keep = [];
                for (const smiles of slice) {
                    const graph = graphFor(smiles);
                    if (graph) {
                        graphs.push(graph);
                        keep.push(smiles);
                    }
                }
                if (!graphs.length) continue;
                const predictions = model.predictGraphs(graphs);
                keep.forEach((smiles, i) => out.set(smiles, predictions[i]));
            }
            return out;
        };
        const attributions = WISP.attribution.attributeMolecules(payload.molecules, chem, predict, {
            chunkSize: 128,
        });
        return attributions.map((row) => Array.from(row));
    }

    const model = WISP.trees.deserializeModel(payload.model);
    const block = featureSet.blocks[payload.featureName];
    if (!block) throw new Error("Unknown feature block: " + payload.featureName);

    predict = (smilesList) => {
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
    const trained = await trainModel(id, mols, featureBlocks, taskType, spec);
    const gridSearch = trained.results;
    const evaluation = trained.evaluation;

    log(id, `Best Model: ${trained.best.model}`);
    if (taskType === "classification") {
        log(
            id,
            `5-fold CV: accuracy ${trained.best.metrics.accuracy.toFixed(3)}, ` +
                `F1 ${trained.best.metrics.f1.toFixed(3)}`
        );
    } else {
        log(id, `With a MAE of: ${trained.best.metrics.mae.toFixed(4)}`);
    }
    log(id, `Feature: ${trained.best.feature}`);
    log(id, ended(stages[1]));

    const featureInfo = {};
    for (const [name, block] of Object.entries(featureBlocks)) {
        featureInfo[name] = { width: block.width, failed: block.failed.length };
    }

    // ---- stage 3: atom attributions — deferred, on purpose
    //
    // This used to attribute every molecule here: 44s of a 68s run even spread
    // across the pool, and almost all of it wasted, because a user looks at a
    // page of 16 molecules and rarely at all 1109. Attribution is now driven
    // from the main thread for the molecules actually being looked at
    // (src/state/attributions.js), using the ATTRIBUTE request below.
    report(id, stages[2], 0.45);
    log(id, `Starting step: ${stages[2]}`);
    const molecules = mols.map((m) => ({ id: m.id, smiles: m.smiles, atoms: m.atoms }));
    if (spec.skipAtomAttributions) {
        log(id, "Skipping Atom Attributions");
    } else {
        const totalAtoms = mols.reduce((sum, m) => sum + m.atoms, 0);
        log(
            id,
            `${mols.length} molecules, ${totalAtoms} heavy atoms — attributed on demand, ` +
                `not up front`
        );
    }
    log(id, ended(stages[2]));

    // ---- stage 4: heatmaps (rendered lazily on the main thread)
    report(id, stages[3], 0.65);
    log(id, `Starting step: ${stages[3]}`);
    log(id, `${molecules.length} heatmap(s) will be drawn on demand`);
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

    // ---- stage 6: everything the delta analytics need except attributions
    //
    // The analysis itself is pure arithmetic over per-atom attributions, so it
    // runs on the main thread once those exist. What has to happen here is the
    // part that needs the model and the chemistry: the model's prediction for
    // each member of a pair, and which atoms the two molecules differ in.
    report(id, stages[5], 0.92);
    log(id, `Starting step: ${stages[5]}`);
    const wispStart = Date.now();

    const pairIds = new Set();
    for (const p of pairs) {
        pairIds.add(p.id1);
        pairIds.add(p.id2);
    }
    const pairMols = mols.filter((m) => pairIds.has(m.id));
    const predictSmilesForPairs = makeSmilesPredictor(trained, () => {});
    const predictedBySmiles = predictSmilesForPairs(pairMols.map((m) => m.smiles));
    /** @type {Array<[string, number]>} */
    const predictions = [];
    for (const m of pairMols) {
        const value = predictedBySmiles.get(m.smiles);
        if (value !== undefined) predictions.push([m.id, value]);
    }

    // Which atoms differ between the two molecules of each pair: the constant
    // SMILES matched back onto both sides, with whatever it does not cover
    // being the variable part.
    let unresolved = 0;
    const resolvedPairs = [];
    for (const pair of pairs) {
        const idx = WISP.mmpdb.resolvePairIndices(pair.smiles1, pair.smiles2, pair.constant, chem);
        if (!idx.first.matched || !idx.second.matched) {
            unresolved++;
            continue;
        }
        resolvedPairs.push({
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
        log(id, `WARNING: ${unresolved} pair(s) had no usable constant match and were left out`);
    }

    const wispInputs = {
        pairs: resolvedPairs,
        predictions,
        targets: Array.from(targetById.entries()),
        testIds: trained.split.test.map((row) => mols[row].id),
        nUnresolved: unresolved,
    };
    log(
        id,
        `${predictions.length} prediction(s) and ${resolvedPairs.length} resolved pair(s) ` +
            `ready for the delta analytics (${((Date.now() - wispStart) / 1000).toFixed(2)}s)`
    );
    log(id, ended(stages[5]));

    const featureImportance = computeImportance(id, featureBlocks, trained, taskType);

    report(id, "done", 1);
    log(id, `WISP done in ${((Date.now() - t0) / 1000).toFixed(2)}s (attributions and the delta analytics run on demand)`);

    return {
        taskType,
        nMolecules: mols.length,
        standardization: built.standardization,
        featureInfo,
        gridSearch,
        evaluation,
        // The molecules themselves; their attributions are computed on demand.
        molecules,
        attributionsDeferred: !spec.skipAtomAttributions,
        // What the main thread needs to attribute a molecule without re-training.
        attributionModel: spec.skipAtomAttributions
            ? null
            : trained.kind === "gnn"
              ? { kind: "gnn", model: WISP.mpnn.serializeModel(trained.model), featureName: trained.best.feature }
              : { kind: "tree", model: WISP.trees.serializeModel(trained.model), featureName: trained.best.feature },
        mmpOverview,
        mmpPairs: pairs,
        featureImportance,
        wispInputs,
    };
}

// ---------------------------------------------------------------- dispatch

self.onmessage = async (ev) => {
    const data = ev.data || {};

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
