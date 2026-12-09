/**
 * On-demand atom attributions.
 *
 * Attributing a molecule means mutating every atom through the organic element
 * set and asking the model what changes — roughly eleven predictions per heavy
 * atom. Over a 1109-molecule dataset that is 82,000 predictions and 44 seconds
 * even spread across four workers, and almost all of it is wasted: the gallery
 * shows sixteen molecules at a time and nobody scrolls through seventy pages.
 *
 * So nothing is attributed until something needs it. The gallery asks for the
 * page it is about to draw; the Δ-analytics panel asks for the molecules in
 * matched pairs, and only when opened. Results are cached in memory and in
 * IndexedDB, so a molecule is attributed once per job and never again.
 *
 * ## The part that is not simply "compute it later"
 *
 * Two quantities in the Python original are properties of the whole dataset,
 * not of one molecule:
 *
 *   - **σ**, the standard deviation of every attribution value pooled, which
 *     every value is divided by (`normalize_atom_attributions`);
 *   - **vmax**, the 70th percentile of each molecule's largest absolute
 *     attribution, which sets the colour scale (`generate_heatmap`).
 *
 * Computing those lazily is impossible, and recomputing them as molecules
 * arrive would mean the colours of a molecule you already looked at silently
 * changing behind you. Instead both are estimated once from a **calibration
 * sample** — every k-th molecule, so the sample is spread across the dataset
 * and is the same on every run — and then held fixed. The sample costs a few
 * seconds; measured against the old whole-dataset pass, σ agrees to within a
 * percent or so, which is far below the precision anything downstream reads.
 *
 * The honest statement: σ and vmax are estimates here, where they were exact
 * before. Everything else is unchanged — a molecule's attributions are the
 * same numbers the eager pass produced, divided by the same kind of σ.
 */

import * as db from "./db.js";

/* global WISP */

/**
 * Molecules per request to a worker.
 *
 * Small on purpose. The latency that matters is one gallery page, sixteen
 * molecules, and a batch is handled by a single worker — at 24 a page was one
 * batch on one worker while the other three sat idle. At 4 a page is four
 * batches that run side by side. The round trip itself costs about a
 * millisecond, model included, so the extra calls are free.
 */
const BATCH = 4;

/** How many molecules the calibration sample uses, at most. */
const CALIBRATION_SAMPLE = 150;

export class AttributionService {
    /**
     * @param {{pool: any}} deps
     */
    constructor(deps) {
        this._pool = deps.pool;
        this._jobId = null;
        /** @type {any} */
        this._spec = null;
        /** Raw (un-normalised) attributions, by molecule id. @type {Map<string, number[]>} */
        this._raw = new Map();
        /** @type {Map<string, {id: string, smiles: string, atoms: number}>} */
        this._molecules = new Map();
        /** @type {Promise<any> | null} */
        this._calibrating = null;
        this._scale = null;
        this._dirty = false;
        /** @type {Map<string, Promise<void>>} */
        this._inFlight = new Map();
        /** Incremented on every load() so stale worker batches cannot leak into a new job. */
        this._session = 0;
    }

    /**
     * Point the service at a job. Loads whatever was computed last time.
     *
     * @param {string} jobId
     * @param {any} result the job result artifact
     * @param {any} [cached] the `attributions` artifact, if already read
     */
    async load(jobId, result, cached) {
        const session = ++this._session;
        this._jobId = jobId;
        this._spec = result && result.attributionModel;
        this._raw = new Map();
        this._molecules = new Map();
        this._calibrating = null;
        this._scale = null;
        this._dirty = false;
        this._inFlight = new Map();

        for (const m of (result && result.molecules) || []) this._molecules.set(m.id, m);

        const stored = cached === undefined ? (await db.artifactsFor(jobId)).attributions : cached;
        if (session !== this._session) return;
        if (stored) {
            for (const [id, values] of stored.raw || []) this._raw.set(id, values);
            this._scale = stored.scale || null;
        }
    }

    /** Can this job be attributed at all? */
    get available() {
        return Boolean(this._spec && this._molecules.size);
    }

    /** The dataset-wide scale, once calibrated. */
    get scale() {
        return this._scale;
    }

    get count() {
        return this._raw.size;
    }

    get total() {
        return this._molecules.size;
    }

    /** Attributions already known for `id`, normalised; null if not computed yet. */
    peek(id) {
        const raw = this._raw.get(id);
        if (!raw || !this._scale) return null;
        return this._normalise(raw);
    }

    /**
     * Establish σ and vmax from a sample spread across the dataset.
     * Concurrent callers share one run.
     *
     * @param {(done: number, total: number) => void} [onProgress]
     */
    calibrate(onProgress) {
        if (this._scale) return Promise.resolve(this._scale);
        if (this._calibrating) return this._calibrating;

        const session = this._session;
        this._calibrating = (async () => {
            const all = Array.from(this._molecules.values());
            // Every k-th molecule rather than a random draw: the sample is then
            // spread across the file and identical on every run, so the colour
            // scale does not wobble between sessions.
            const step = Math.max(1, Math.ceil(all.length / CALIBRATION_SAMPLE));
            const sample = all.filter((_, i) => i % step === 0);

            await this._computeMissing(sample, onProgress, session);
            if (session !== this._session) return null;

            const rows = [];
            for (const m of sample) {
                const raw = this._raw.get(m.id);
                if (raw) rows.push(raw);
            }

            const sigma = populationStd(rows);
            // vmax is the 70th percentile of each molecule's largest absolute
            // attribution, measured on the normalised values.
            const perMolecule = rows
                .map((row) => {
                    let max = 0;
                    for (const v of row) {
                        const a = Math.abs(v || 0);
                        if (a > max) max = a;
                    }
                    return sigma > 0 ? max / sigma : max;
                })
                .sort((a, b) => a - b);

            this._scale = {
                sigma: sigma > 0 ? sigma : 1,
                vmax: percentile(perMolecule, 0.7) || 1,
                sampleSize: rows.length,
                datasetSize: all.length,
            };
            this._dirty = true;
            await this._persist(session);
            return this._scale;
        })();

        return this._calibrating;
    }

    /**
     * Attributions for these molecule ids, computing whatever is missing.
     *
     * @param {string[]} ids
     * @param {(done: number, total: number) => void} [onProgress]
     * @returns {Promise<Map<string, number[]>>}
     */
    async ensure(ids, onProgress) {
        if (!this.available) return new Map();
        const session = this._session;
        await this.calibrate();
        if (session !== this._session) return new Map();

        const wanted = ids.map((id) => this._molecules.get(id)).filter(Boolean);
        await this._computeMissing(wanted, onProgress, session);
        if (session !== this._session) return new Map();
        await this._persist(session);
        if (session !== this._session) return new Map();

        const out = new Map();
        for (const id of ids) {
            const raw = this._raw.get(id);
            if (raw) out.set(id, this._normalise(raw));
        }
        return out;
    }

    /** @private Divide by the calibrated σ, as normalize_atom_attributions does. */
    _normalise(raw) {
        const sigma = (this._scale && this._scale.sigma) || 1;
        return raw.map((v) => v / sigma);
    }

    /**
     * @private
     * Compute whatever of `molecules` is not cached, in batches across the
     * pool. A molecule already being computed by another caller is awaited
     * rather than computed twice — the gallery and the analytics panel ask for
     * overlapping sets all the time.
     */
    async _computeMissing(molecules, onProgress, session) {
        const todo = [];
        const waits = [];
        for (const m of molecules) {
            if (this._raw.has(m.id)) continue;
            const pending = this._inFlight.get(m.id);
            if (pending) waits.push(pending);
            else todo.push(m);
        }

        const total = todo.length;
        if (!total) {
            await Promise.all(waits);
            return;
        }

        const batches = [];
        for (let i = 0; i < todo.length; i += BATCH) batches.push(todo.slice(i, i + BATCH));

        let done = 0;
        if (onProgress && session === this._session) onProgress(0, total);

        // One in-flight batch per worker, refilled as each finishes, so every
        // worker stays busy without queueing the whole dataset at once.
        const lanes = Math.max(1, this._pool.size);
        let next = 0;

        const runLane = async () => {
            while (next < batches.length && session === this._session) {
                const batch = batches[next++];
                const settle = this._runBatch(batch, session);
                for (const m of batch) this._inFlight.set(m.id, settle);
                try {
                    await settle;
                } finally {
                    if (session === this._session) {
                        for (const m of batch) this._inFlight.delete(m.id);
                    }
                }
                done += batch.length;
                if (onProgress && session === this._session) onProgress(Math.min(done, total), total);
            }
        };

        await Promise.all(Array.from({ length: Math.min(lanes, batches.length) }, runLane));
        await Promise.all(waits);
        if (session === this._session) this._dirty = true;
    }

    /** @private */
    async _runBatch(batch, session) {
        const spec = this._spec;
        const rows = await this._pool.run(WISP.REQ.ATTRIBUTE, {
            kind: spec.kind || "tree",
            model: spec.model,
            featureName: spec.featureName,
            molecules: batch.map((m) => ({ smiles: m.smiles, atoms: m.atoms })),
        });
        if (session !== this._session) return;
        batch.forEach((m, i) => {
            if (rows[i]) this._raw.set(m.id, rows[i]);
        });
    }

    /** @private Write the cache back, so a reopened job costs nothing. */
    async _persist(session) {
        if (session !== this._session || !this._dirty || !this._jobId) return;
        const jobId = this._jobId;
        const payload = { raw: Array.from(this._raw.entries()), scale: this._scale };
        this._dirty = false;
        await db.putArtifacts(jobId, { attributions: payload });
    }
}

/** Population standard deviation over every finite value, as numpy's nanstd. */
function populationStd(rows) {
    let count = 0;
    let total = 0;
    for (const row of rows) {
        for (const v of row) {
            if (Number.isFinite(v)) {
                total += v;
                count++;
            }
        }
    }
    if (!count) return 0;
    const mean = total / count;
    let variance = 0;
    for (const row of rows) {
        for (const v of row) {
            if (Number.isFinite(v)) variance += (v - mean) * (v - mean);
        }
    }
    return Math.sqrt(variance / count);
}

/** Linear-interpolating percentile over a sorted array, as numpy's default. */
function percentile(sorted, q) {
    if (!sorted.length) return 0;
    const pos = (sorted.length - 1) * q;
    const lo = Math.floor(pos);
    const hi = Math.ceil(pos);
    if (lo === hi) return sorted[lo];
    return sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo);
}
