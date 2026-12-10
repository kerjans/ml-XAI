/**
 * Minimal IndexedDB wrapper — no dependencies.
 *
 * This replaces the per-job `working_dir` of the Python app. The Tornado
 * version kept artifacts on disk and only the job *list* in localStorage;
 * localStorage is far too small for heatmaps, so everything lives here.
 *
 * Stores:
 *   jobs       { id, name, status, createdAt, spec, progress, logOut, logErr }
 *   datasets   { jobId, filename, text }          raw uploaded text
 *   artifacts  { jobId, name, data }              one row per result artifact
 */

const DB_NAME = "wisp-js";
const DB_VERSION = 1;

/** @type {Promise<IDBDatabase> | null} */
let pending = null;

/** @returns {Promise<IDBDatabase>} */
function open() {
    if (pending) return pending;
    pending = new Promise((resolve, reject) => {
        const req = indexedDB.open(DB_NAME, DB_VERSION);
        req.onupgradeneeded = () => {
            const db = req.result;
            if (!db.objectStoreNames.contains("jobs")) {
                const jobs = db.createObjectStore("jobs", { keyPath: "id" });
                jobs.createIndex("createdAt", "createdAt");
            }
            if (!db.objectStoreNames.contains("datasets")) {
                db.createObjectStore("datasets", { keyPath: "jobId" });
            }
            if (!db.objectStoreNames.contains("artifacts")) {
                db.createObjectStore("artifacts", { keyPath: ["jobId", "name"] });
            }
        };
        req.onsuccess = () => resolve(req.result);
        req.onerror = () => reject(req.error);
    });
    return pending;
}

/**
 * @param {string} store
 * @param {IDBTransactionMode} mode
 * @param {(s: IDBObjectStore) => IDBRequest} fn
 * @returns {Promise<any>}
 */
async function run(store, mode, fn) {
    const db = await open();
    return new Promise((resolve, reject) => {
        const tx = db.transaction(store, mode);
        const req = fn(tx.objectStore(store));
        req.onsuccess = () => resolve(req.result);
        req.onerror = () => reject(req.error);
    });
}

/**
 * @param {string} store
 * @param {any} value
 */
export function put(store, value) {
    return run(store, "readwrite", (s) => s.put(value));
}

/**
 * @param {string} store
 * @param {any} key
 */
export function get(store, key) {
    return run(store, "readonly", (s) => s.get(key));
}

/** @param {string} store */
export function getAll(store) {
    return run(store, "readonly", (s) => s.getAll());
}

/**
 * @param {string} store
 * @param {any} key
 */
export function remove(store, key) {
    return run(store, "readwrite", (s) => s.delete(key));
}

/**
 * All artifacts belonging to one job, as a name -> data map.
 * @param {string} jobId
 * @returns {Promise<Record<string, any>>}
 */
export async function artifactsFor(jobId) {
    const db = await open();
    return new Promise((resolve, reject) => {
        const tx = db.transaction("artifacts", "readonly");
        const store = tx.objectStore("artifacts");
        // Key is [jobId, name]; bound the range to this job.
        const range = IDBKeyRange.bound([jobId, ""], [jobId, "￿"]);
        const req = store.openCursor(range);
        /** @type {Record<string, any>} */
        const out = {};
        req.onsuccess = () => {
            const cursor = req.result;
            if (cursor) {
                out[cursor.value.name] = cursor.value.data;
                cursor.continue();
            } else {
                resolve(out);
            }
        };
        req.onerror = () => reject(req.error);
    });
}

/**
 * @param {string} jobId
 * @param {Record<string, any>} artifacts
 */
export async function putArtifacts(jobId, artifacts) {
    const db = await open();
    return new Promise((resolve, reject) => {
        const tx = db.transaction("artifacts", "readwrite");
        const store = tx.objectStore("artifacts");
        for (const [name, data] of Object.entries(artifacts)) {
            store.put({ jobId, name, data });
        }
        tx.oncomplete = () => resolve(undefined);
        tx.onerror = () => reject(tx.error);
    });
}

/**
 * Remove every artifact belonging to one job.
 * @param {string} jobId
 */
export async function removeArtifacts(jobId) {
    const db = await open();
    return new Promise((resolve, reject) => {
        const tx = db.transaction("artifacts", "readwrite");
        const store = tx.objectStore("artifacts");
        const range = IDBKeyRange.bound([jobId, ""], [jobId, "\uffff"]);
        const req = store.openCursor(range);
        req.onsuccess = () => {
            const cursor = req.result;
            if (cursor) {
                cursor.delete();
                cursor.continue();
            }
        };
        tx.oncomplete = () => resolve(undefined);
        tx.onerror = () => reject(tx.error);
    });
}
