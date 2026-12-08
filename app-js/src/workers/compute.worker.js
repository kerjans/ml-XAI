/*
 * Compute worker (classic worker — importScripts is required for the vendored
 * Emscripten/UMD builds, which ES module workers cannot load).
 *
 * Phase 0 status:
 *   - `guessColumns` is REAL: it parses CSV/SDF and detects SMILES columns by
 *     actually parsing sample values with RDKit.
 *   - `runJob` is a MOCK pipeline. It walks the real stage list, reads the real
 *     molecules and their real atom counts, and then fabricates the numbers.
 *     Everything it returns is labelled as mock in the UI. Phases 2-6 replace
 *     the bodies of the stage functions one at a time.
 */

/* global d3, initRDKitModule, WISP */

importScripts("../../vendor/d3.v7.min.js");
importScripts("../../vendor/RDKit_minimal.js");
importScripts("../shared/protocol.js");

const WASM_URL = new URL("../../vendor/RDKit_minimal.wasm", self.location.href).href;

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

// ---------------------------------------------------------------- utilities

/** Deterministic PRNG, so a given dataset always yields the same mock run. */
function mulberry32(seed) {
    let a = seed >>> 0;
    return function () {
        a = (a + 0x6d2b79f5) >>> 0;
        let t = Math.imul(a ^ (a >>> 15), 1 | a);
        t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
        return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
}

function hashString(str) {
    let h = 2166136261;
    for (let i = 0; i < str.length; i++) {
        h ^= str.charCodeAt(i);
        h = Math.imul(h, 16777619);
    }
    return h >>> 0;
}

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

/** Run `fn` with a parsed mol, always freeing it. */
function withMol(smilesOrBlock, fn) {
    if (!RDKit || !smilesOrBlock) return null;
    let mol = null;
    try {
        mol = RDKit.get_mol(smilesOrBlock);
        if (!mol || !mol.is_valid()) return null;
        return fn(mol);
    } catch (err) {
        return null;
    } finally {
        if (mol && mol.delete) mol.delete();
    }
}

// ---------------------------------------------------------------- parsing

/** Mirrors `_is_sdf_file` in WISP/app/app.py. */
function isSdf(text) {
    const head = text.slice(0, 200000).split("\n");
    for (const line of head) {
        const t = line.trim();
        if (t === "$$$$" || t === "$$$") return true;
    }
    return false;
}

/**
 * Pick a delimiter. Python tried "," then "\t" then ";" and took the first that
 * did not raise; pandas almost never raises, so a tab-separated file could end
 * up as a single column. We score the candidates on the header instead, which
 * is strictly better and documented as a deliberate divergence.
 */
function sniffDelimiter(text) {
    const firstLine = text.slice(0, 64000).split(/\r?\n/)[0] || "";
    const candidates = [",", "\t", ";"];
    let best = ",";
    let bestCount = 0;
    for (const d of candidates) {
        const n = d3.dsvFormat(d).parseRows(firstLine)[0]?.length || 0;
        if (n > bestCount) {
            bestCount = n;
            best = d;
        }
    }
    return best;
}

/** @returns {{rows: object[], columns: string[], format: string}} */
function parseCsv(text) {
    const delim = sniffDelimiter(text);
    const parsed = d3.dsvFormat(delim).parse(text);
    return {
        rows: parsed,
        columns: parsed.columns || [],
        format: delim === "," ? "csv" : delim === "\t" ? "tsv" : "csv (semicolon)",
    };
}

/**
 * Parse an SDF into rows. Each record contributes its data fields plus a
 * `smiles` column derived from the molblock, matching what PandasTools.LoadSDF
 * plus the Python app's `_load_sdf_block` produced.
 */
function parseSdf(text) {
    const blocks = text.split(/^\s*\$\$\$\$\s*$/m);
    /** @type {object[]} */
    const rows = [];
    const columnSet = new Set(["smiles"]);

    for (const block of blocks) {
        if (!block.trim()) continue;

        const endIdx = block.indexOf("M  END");
        const molblock = endIdx >= 0 ? block.slice(0, endIdx + 6) : block;
        const smiles = withMol(molblock, (m) => m.get_smiles());
        if (!smiles) continue;

        /** @type {Record<string, string>} */
        const row = { smiles };

        // Data fields look like:  > <TAG>\nvalue
        const tail = endIdx >= 0 ? block.slice(endIdx + 6) : "";
        const fieldRe = />\s*<([^>]+)>[^\n]*\n([\s\S]*?)(?=\n>\s*<|\n\s*$|$)/g;
        let match;
        while ((match = fieldRe.exec(tail)) !== null) {
            const tag = match[1].trim();
            const value = match[2].trim();
            if (tag) {
                row[tag] = value;
                columnSet.add(tag);
            }
        }
        rows.push(row);
    }

    return { rows, columns: Array.from(columnSet), format: "sdf" };
}

function parseDataset(text) {
    return isSdf(text) ? parseSdf(text) : parseCsv(text);
}

// ---------------------------------------------------------------- sniffing

/** Up to `n` non-empty sample values from a column. */
function sampleValues(rows, column, n) {
    const out = [];
    for (const row of rows) {
        const v = row[column];
        if (v !== undefined && v !== null && String(v).trim() !== "") {
            out.push(String(v).trim());
            if (out.length >= n) break;
        }
    }
    return out;
}

/** Columns whose sample values parse as molecules with at least one atom. */
function sniffSmilesColumns(rows, columns) {
    const hits = [];
    for (const col of columns) {
        const samples = sampleValues(rows, col, 10);
        if (!samples.length) continue;
        let score = 0;
        for (const s of samples) {
            const atoms = withMol(s, (m) => m.get_num_atoms());
            if (atoms && atoms > 0) score++;
        }
        if (score > 0) hits.push({ col, score, n: samples.length });
    }
    // Strongest candidates first — Python returned them alphabetically.
    hits.sort((a, b) => b.score / b.n - a.score / a.n);
    return hits.map((h) => h.col);
}

function isNumeric(v) {
    if (v === undefined || v === null) return false;
    const s = String(v).trim();
    if (s === "") return false;
    return Number.isFinite(Number(s));
}

function sniffFloatColumns(rows, columns) {
    const hits = [];
    for (const col of columns) {
        const samples = sampleValues(rows, col, 10);
        if (!samples.length) continue;
        const score = samples.filter(isNumeric).length;
        if (score > 0) hits.push({ col, ratio: score / samples.length });
    }
    hits.sort((a, b) => b.ratio - a.ratio);
    return hits.map((h) => h.col);
}

function guessColumns(payload) {
    const { rows, columns, format } = parseDataset(payload.text);
    if (!rows.length) throw new Error("No rows could be parsed from this file.");

    const smilesColumns = sniffSmilesColumns(rows, columns);
    const floatColumns = sniffFloatColumns(rows, columns);

    // Python: last column whose *name* contains "smi"; else best sniffed one.
    let smilesCol = null;
    for (const col of columns) if (col.toLowerCase().includes("smi")) smilesCol = col;
    if (!smilesCol) smilesCol = smilesColumns[0] || null;

    // Python: last numeric column. Exclude the chosen SMILES column.
    let targetCol = null;
    for (const col of floatColumns) if (col !== smilesCol) targetCol = col;
    if (!targetCol) targetCol = floatColumns.find((c) => c !== smilesCol) || null;

    return {
        format,
        nRows: rows.length,
        columns,
        smilesColumns,
        floatColumns,
        smilesCol,
        targetCol,
    };
}

// ---------------------------------------------------------------- mock run

const MAX_ROWS = 5000; // same cap as the Python app

function report(id, stage, fraction) {
    self.postMessage({ id, type: WISP.RES.PROGRESS, stage, fraction });
}

function log(id, line, stream) {
    self.postMessage({ id, type: WISP.RES.LOG, line, stream: stream || "out" });
}

/**
 * Collect the usable molecules: parse, keep valid ones, record atom counts.
 * This part is real — it is the only honest way to size the mock attributions.
 */
function collectMolecules(rows, smilesCol, targetCol, rng) {
    let working = rows;
    let downsampled = false;
    if (working.length > MAX_ROWS) {
        const shuffled = working.slice();
        for (let i = shuffled.length - 1; i > 0; i--) {
            const j = Math.floor(rng() * (i + 1));
            [shuffled[i], shuffled[j]] = [shuffled[j], shuffled[i]];
        }
        working = shuffled.slice(0, MAX_ROWS);
        downsampled = true;
    }

    const mols = [];
    let invalid = 0;
    working.forEach((row, index) => {
        const smiles = row[smilesCol];
        const target = Number(row[targetCol]);
        if (!smiles || !Number.isFinite(target)) {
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
        mols.push({ id: String(index), smiles: info.canonical, atoms: info.atoms, target });
    });

    return { mols, invalid, downsampled };
}

function detectTaskType(mols) {
    const uniq = new Set(mols.map((m) => m.target));
    return uniq.size === 2 ? "classification" : "regression";
}

async function runJob(id, payload) {
    const t0 = Date.now();
    const { text, spec } = payload;
    const rng = mulberry32(hashString(spec.smilesCol + spec.targetCol + text.length));

    const { rows } = parseDataset(text);
    const stages = WISP.STAGES;
    const stageTime = (name) => `Ending step: ${name}`;

    // ---- stage 1: standardization (real parsing, no standardizer yet)
    report(id, stages[0], 0.02);
    log(id, `Starting step: ${stages[0]}`);
    const { mols, invalid, downsampled } = collectMolecules(rows, spec.smilesCol, spec.targetCol, rng);
    if (!mols.length) throw new Error("No molecules in this dataset could be parsed and paired with a numeric target.");
    if (downsampled) log(id, `WARNING: DOWNSAMPLE data to ${MAX_ROWS} entries`);
    if (invalid) log(id, `${invalid} row(s) skipped (unparseable SMILES or non-numeric target)`);
    log(id, "NOTE: full standardization is not implemented yet (phase 2)", "out");
    log(id, stageTime(stages[0]));

    const taskType = detectTaskType(mols);
    log(id, `Task type: ${taskType}`);

    // ---- stage 2: train model (mock)
    report(id, stages[1], 0.2);
    log(id, `Starting step: ${stages[1]}`);
    await sleep(350);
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
    log(id, stageTime(stages[1]));

    // Mock test-set predictions: target plus noise, so the parity plot looks real.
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
    /** @type {{id: string, smiles: string, attributions: number[]}[]} */
    let heatmaps = [];
    if (spec.skipAtomAttributions) {
        log(id, "Skipping Atom Attributions");
        heatmaps = mols.map((m) => ({
            id: m.id,
            smiles: m.smiles,
            attributions: new Array(m.atoms).fill(0),
        }));
    } else {
        await sleep(400);
        const totalAtoms = mols.reduce((s, m) => s + m.atoms, 0);
        log(id, `${mols.length} molecules, ${totalAtoms} heavy atoms`);
        log(id, `real pipeline would need ~${totalAtoms * 11} predictions here`);
        heatmaps = mols.map((m) => {
            const r = mulberry32(hashString(m.smiles));
            return {
                id: m.id,
                smiles: m.smiles,
                attributions: Array.from({ length: m.atoms }, () => (r() - 0.5) * 2),
            };
        });
    }
    log(id, stageTime(stages[2]));

    // ---- stage 4: heatmaps (rendered lazily on the main thread)
    report(id, stages[3], 0.65);
    log(id, `Starting step: ${stages[3]}`);
    log(id, `${heatmaps.length} heatmap(s) will be rendered on demand`);
    log(id, stageTime(stages[3]));

    // ---- stage 5: MMPs (mock pairing, real target differences)
    report(id, stages[4], 0.8);
    log(id, `Starting step: ${stages[4]}`);
    await sleep(250);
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
    log(id, stageTime(stages[4]));

    // ---- stage 6: predict on MMPs (mock)
    report(id, stages[5], 0.92);
    log(id, `Starting step: ${stages[5]}`);
    await sleep(150);
    log(id, stageTime(stages[5]));

    const featureImportance = [
        "CrippenClogP", "CrippenMR", "tpsa", "amw", "NumRotatableBonds",
        "FractionCSP3", "NumHBD", "NumHBA", "labuteASA", "chi1v",
    ].map((name) => {
        const r = mulberry32(hashString(name));
        const mean = r() * 0.35;
        return {
            name,
            mean,
            std: mean * 0.3,
            samples: Array.from({ length: 10 }, () => mean + (r() - 0.5) * mean * 0.8),
        };
    }).sort((a, b) => b.mean - a.mean);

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
