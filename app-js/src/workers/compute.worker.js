/*
 * Compute worker (classic worker — importScripts is required for the vendored
 * Emscripten/UMD builds, which ES module workers cannot load).
 *
 * Phase 1 status:
 *   - Ingest is REAL and lives in src/shared/ingest.js: delimiter sniffing,
 *     CSV/SDF parsing, column inference, whole-dataset validation and seeded
 *     downsampling. This worker only supplies the RDKit-backed callbacks.
 *   - `runJob` is still a MOCK pipeline. It walks the real stage list over the
 *     real, validated molecules and their real atom counts, then fabricates the
 *     numbers. Everything it returns is labelled as mock in the UI. Phases 2-6
 *     replace the stage bodies one at a time.
 */

/* global d3, initRDKitModule, WISP */

importScripts("../../vendor/d3.v7.min.js");
importScripts("../../vendor/RDKit_minimal.js");
importScripts("../shared/protocol.js");
importScripts("../shared/ingest.js");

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

/** Run `fn` with a parsed mol, always freeing it. */
function withMol(input, fn) {
    if (!RDKit || !input) return null;
    let mol = null;
    try {
        mol = RDKit.get_mol(input);
        if (!mol || !mol.is_valid()) return null;
        return fn(mol);
    } catch (err) {
        return null;
    } finally {
        if (mol && mol.delete) mol.delete();
    }
}

/**
 * Parsing every candidate value repeatedly is the single hottest thing the
 * ingest path does, so memoise it. Bounded so a huge file cannot grow it
 * without limit.
 */
const molCache = new Map();
const MOL_CACHE_LIMIT = 20000;

function isMolecule(value) {
    if (!value) return false;
    const cached = molCache.get(value);
    if (cached !== undefined) return cached;

    const atoms = withMol(value, (m) => m.get_num_atoms());
    const ok = Boolean(atoms && atoms > 0);
    if (molCache.size < MOL_CACHE_LIMIT) molCache.set(value, ok);
    return ok;
}

function molblockToSmiles(molblock) {
    return withMol(molblock, (m) => m.get_smiles());
}

const ingestDeps = { molblockToSmiles };

// --------------------------------------------------------------- requests

/**
 * Parse a dataset and infer its columns.
 * Returns preview rows and validation stats for the inferred selection, so the
 * UI can show the user what it is about to run on.
 */
function guessColumns(payload) {
    const ing = WISP.ingest;
    const parsed = ing.parseDataset(payload.text, ingestDeps);
    if (!parsed.rows.length) {
        throw new Error("No rows could be parsed from this file.");
    }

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
        preview: {
            columns,
            rows: rows.slice(0, PREVIEW_ROWS),
        },
    };
}

/** Re-validate after the user changes a column selection. */
function validateSelection(payload) {
    const ing = WISP.ingest;
    const parsed = ing.parseDataset(payload.text, ingestDeps);
    return ing.validateSelection(parsed.rows, payload.smilesCol, payload.targetCol, isMolecule);
}

// --------------------------------------------------------------- mock run

function report(id, stage, fraction) {
    self.postMessage({ id, type: WISP.RES.PROGRESS, stage, fraction });
}

function log(id, line, stream) {
    self.postMessage({ id, type: WISP.RES.LOG, line, stream: stream || "out" });
}

/**
 * Build the working molecule set: keep rows with a parseable SMILES and a
 * numeric target, apply the 5000-row cap, record real atom counts.
 * This part is real — it is the only honest way to size the mock attributions.
 */
function collectMolecules(rows, spec, rng) {
    const ing = WISP.ingest;

    const kept = [];
    let invalid = 0;
    rows.forEach((row, index) => {
        const smiles = row[spec.smilesCol];
        const target = Number(row[spec.targetCol]);
        if (ing.isBlank(smiles) || !Number.isFinite(target)) {
            invalid++;
            return;
        }
        const info = withMol(String(smiles).trim(), (m) => ({
            canonical: m.get_smiles(),
            atoms: m.get_num_atoms(),
        }));
        if (!info || !info.atoms) {
            invalid++;
            return;
        }
        const id = spec.idCol && !ing.isBlank(row[spec.idCol]) ? String(row[spec.idCol]) : String(index);
        kept.push({ id, smiles: info.canonical, atoms: info.atoms, target });
    });

    const capped = ing.capRows(kept, ing.MAX_ROWS, rng);
    return { mols: capped.rows, invalid, downsampled: capped.downsampled };
}

async function runJob(id, payload) {
    const t0 = Date.now();
    const ing = WISP.ingest;
    const { text, spec } = payload;
    const rng = ing.mulberry32(ing.hashString(spec.smilesCol + spec.targetCol + text.length));

    const parsed = ing.parseDataset(text, ingestDeps);
    const stages = WISP.STAGES;
    const ended = (name) => `Ending step: ${name}`;

    // ---- stage 1: standardization (real parsing + filtering, no standardizer)
    report(id, stages[0], 0.02);
    log(id, `Starting step: ${stages[0]}`);
    const { mols, invalid, downsampled } = collectMolecules(parsed.rows, spec, rng);
    if (!mols.length) {
        throw new Error("No molecules could be parsed together with a numeric target.");
    }
    if (downsampled) log(id, `WARNING: DOWNSAMPLE data to ${ing.MAX_ROWS} entries`);
    if (invalid) log(id, `${invalid} row(s) skipped (unparseable SMILES or non-numeric target)`);
    log(id, "NOTE: full standardization is not implemented yet (phase 2)");
    log(id, ended(stages[0]));

    const taskType = ing.detectTaskType(mols.map((m) => m.target));
    log(id, `Task type: ${taskType}`);
    log(id, `${mols.length} molecule(s) retained`);

    // ---- stage 2: train model (mock)
    report(id, stages[1], 0.2);
    log(id, `Starting step: ${stages[1]}`);
    await sleep(300);
    const features = ["RDK_Fingerprint", "descriptors"];
    const models = ["HistGradientBoostingRegressor", "RandomForestRegressor"];
    const gridSearch = [];
    for (const model of models) {
        for (const feature of features) {
            const mae = 0.4 + rng() * 1.2;
            gridSearch.push({
                model,
                feature,
                r2: Math.max(0, 1 - mae / 2.2),
                R2: Math.max(0, 1 - mae / 2.3),
                mae,
                rmse: mae * 1.25,
            });
        }
    }
    gridSearch.sort((a, b) => a.mae - b.mae);
    const best = gridSearch[0];
    log(id, `Best Model: ${best.model}`);
    log(id, `With a MAE of: ${best.mae.toFixed(4)}`);
    log(id, `Feature: ${best.feature}`);
    log(id, ended(stages[1]));

    const testSize = Math.max(1, Math.round(mols.length / 5));
    const evaluation = {
        taskType,
        points: mols.slice(0, testSize).map((m) => ({
            experimental: m.target,
            predicted: m.target + (rng() - 0.5) * 2 * best.mae,
        })),
        metrics: { r2: best.r2, R2: best.R2, mae: best.mae, rmse: best.rmse },
    };

    // ---- stage 3: atom attributions (mock values, real atom counts)
    report(id, stages[2], 0.45);
    log(id, `Starting step: ${stages[2]}`);
    let heatmaps;
    if (spec.skipAtomAttributions) {
        log(id, "Skipping Atom Attributions");
        heatmaps = mols.map((m) => ({ id: m.id, smiles: m.smiles, attributions: new Array(m.atoms).fill(0) }));
    } else {
        await sleep(350);
        const totalAtoms = mols.reduce((s, m) => s + m.atoms, 0);
        log(id, `${mols.length} molecules, ${totalAtoms} heavy atoms`);
        log(id, `the real attributor will need ~${totalAtoms * 11} predictions here`);
        heatmaps = mols.map((m) => {
            const r = ing.mulberry32(ing.hashString(m.smiles));
            return {
                id: m.id,
                smiles: m.smiles,
                attributions: Array.from({ length: m.atoms }, () => (r() - 0.5) * 2),
            };
        });
    }
    log(id, ended(stages[2]));

    // ---- stage 4: heatmaps (rendered lazily on the main thread)
    report(id, stages[3], 0.65);
    log(id, `Starting step: ${stages[3]}`);
    log(id, `${heatmaps.length} heatmap(s) will be rendered on demand`);
    log(id, ended(stages[3]));

    // ---- stage 5: MMPs (mock pairing, real target differences)
    report(id, stages[4], 0.8);
    log(id, `Starting step: ${stages[4]}`);
    await sleep(200);
    const RULES = [
        "[*:1]H>>[*:1]C", "[*:1]H>>[*:1]F", "[*:1]H>>[*:1]Cl", "[*:1]C>>[*:1]CC",
        "[*:1]OC>>[*:1]O", "[*:1]F>>[*:1]Cl", "[*:1]H>>[*:1]O", "[*:1]C>>[*:1]N",
        "[*:1]Br>>[*:1]Cl", "[*:1]H>>[*:1]C#N", "[*:1]CC>>[*:1]C(F)(F)F", "[*:1]N>>[*:1]NC",
    ];
    const nPairs = Math.min(400, Math.max(8, Math.floor(mols.length * 0.6)));
    const mmpOverview = [];
    for (let i = 0; i < nPairs; i++) {
        const a = mols[Math.floor(rng() * mols.length)];
        const b = mols[Math.floor(rng() * mols.length)];
        if (a.id === b.id) continue;
        mmpOverview.push({
            rule: RULES[Math.floor(rng() * RULES.length)],
            // Sign convention of the Python MMP overview endpoint: target_2 - target_1.
            targetDiff: b.target - a.target,
            smiles1: a.smiles,
            smiles2: b.smiles,
        });
    }
    log(id, `${mmpOverview.length} pair(s) (mock)`);
    log(id, ended(stages[4]));

    // ---- stage 6: predict on MMPs (mock)
    report(id, stages[5], 0.92);
    log(id, `Starting step: ${stages[5]}`);
    await sleep(120);
    log(id, ended(stages[5]));

    const featureImportance = [
        "CrippenClogP", "CrippenMR", "tpsa", "amw", "NumRotatableBonds",
        "FractionCSP3", "NumHBD", "NumHBA", "labuteASA", "chi1v",
    ]
        .map((name) => {
            const r = ing.mulberry32(ing.hashString(name));
            const mean = r() * 0.35;
            return {
                name,
                mean,
                std: mean * 0.3,
                samples: Array.from({ length: 10 }, () => mean + (r() - 0.5) * mean * 0.8),
            };
        })
        .sort((a, b) => b.mean - a.mean);

    const wispSummary = {
        taskType,
        nMolecules: mols.length,
        nPairs: mmpOverview.length,
        accuracy: {
            whole: { training: 0.5 + rng() * 0.4, test: 0.4 + rng() * 0.4 },
            fragment: { training: 0.5 + rng() * 0.4, test: 0.4 + rng() * 0.4 },
        },
        r2: {
            wholeTraining: rng() * 0.7,
            fragmentTraining: rng() * 0.8,
            wholeTest: rng() * 0.6,
        },
    };

    report(id, "done", 1);
    log(id, `WISP done (mock) in ${((Date.now() - t0) / 1000).toFixed(2)}s`);

    return {
        mock: true,
        taskType,
        nMolecules: mols.length,
        gridSearch,
        evaluation,
        heatmaps,
        mmpOverview,
        featureImportance,
        wispSummary,
    };
}

// ---------------------------------------------------------------- dispatch

self.onmessage = async (ev) => {
    const { id, kind, payload } = ev.data || {};
    try {
        if (!RDKit) throw new Error("RDKit is not ready yet.");

        let result;
        if (kind === WISP.REQ.PING) {
            result = { version: RDKit.version() };
        } else if (kind === WISP.REQ.GUESS_COLUMNS) {
            result = guessColumns(payload);
        } else if (kind === WISP.REQ.VALIDATE_SELECTION) {
            result = validateSelection(payload);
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
