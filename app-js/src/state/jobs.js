/**
 * Job model.
 *
 * A job is a named, dated, re-openable result set — the same mental model as
 * the Python app, where a job was a directory plus a metadata.json. Ids keep
 * the Python format `<YYYY_MM_DD_HH_MM_SS>__<hex>` so they stay sortable and
 * recognisable.
 */

import * as db from "./db.js";

/**
 * @typedef {"running" | "done" | "failed" | "cancelled"} JobStatus
 *
 * @typedef {object} JobSpec
 * @property {string} filename
 * @property {string} smilesCol
 * @property {string} targetCol
 * @property {string} idCol
 * @property {boolean} skipAtomAttributions always false from the UI; see upload.js
 *
 * @typedef {object} Job
 * @property {string} id
 * @property {string} name
 * @property {JobStatus} status
 * @property {number} createdAt
 * @property {JobSpec} spec
 * @property {{stage: string, fraction: number}} progress
 * @property {string[]} logOut
 * @property {string[]} logErr
 */

/**
 * @param {string} name
 * @param {JobSpec} spec
 * @returns {Job}
 */
export function create(name, spec) {
    const WISP = /** @type {any} */ (globalThis).WISP;
    return {
        id: WISP.makeJobId(),
        name: name || "untitled",
        status: "running",
        createdAt: Date.now(),
        spec,
        progress: { stage: "queued", fraction: 0 },
        logOut: [],
        logErr: [],
    };
}

/** @param {Job} job */
export function save(job) {
    return db.put("jobs", job);
}

/** @returns {Promise<Job[]>} newest first */
export async function list() {
    /** @type {Job[]} */
    const all = await db.getAll("jobs");
    return all.sort((a, b) => b.createdAt - a.createdAt);
}

/** @param {string} id @returns {Promise<Job | undefined>} */
export function load(id) {
    return db.get("jobs", id);
}

/** @param {string} id */
export async function destroy(id) {
    await db.remove("jobs", id);
    await db.remove("datasets", id);
    await db.removeArtifacts(id);
}

/**
 * Mark jobs left in "running" state from a previous session as failed.
 * @returns {Promise<number>} number of recovered jobs
 */
export async function recoverInterrupted() {
    const all = await list();
    let count = 0;
    for (const job of all) {
        if (job.status !== "running") continue;
        job.status = "failed";
        job.logErr = (job.logErr || []).concat(
            "Interrupted: the page was reloaded or closed before this job finished."
        );
        await save(job);
        count++;
    }
    return count;
}

/**
 * The displayed status. Respects the job's recorded status rather than
 * overriding a finished job to "failed" on non-fatal warnings in stderr.
 * @param {Job} job
 * @returns {JobStatus}
 */
export function displayStatus(job) {
    return job.status;
}

/**
 * Split an id into its timestamp and hash halves, for display.
 * @param {string} id
 */
export function idParts(id) {
    const [stamp, hash] = id.split("__");
    return { stamp: stamp || id, hash: (hash || "").slice(0, 8) };
}
