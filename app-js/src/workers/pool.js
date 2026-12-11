/**
 * Worker pool — main-thread side.
 *
 * The Python app used a ProcessPoolExecutor(max_workers=4); this is the
 * browser equivalent. Atom attribution is ~70% of the pipeline runtime and
 * parallelises per molecule, so having several workers is the one structural
 * advantage this port has over the single-threaded Python version.
 *
 * The workers are *classic* workers: they need importScripts() to load the
 * vendored RDKit and d3 builds, which ES module workers cannot do.
 */

/**
 * @typedef {object} RunHandlers
 * @property {(stage: string, fraction: number) => void} [onProgress]
 * @property {(line: string, stream?: "out" | "err") => void} [onLog]
 * @property {AbortSignal} [signal]
 */

function makeAbortError() {
    const err = new Error("Job cancelled.");
    err.name = "AbortError";
    return err;
}

export class WorkerPool {
    /**
     * @param {URL | string} scriptUrl
     * @param {number} [size]
     */
    constructor(scriptUrl, size) {
        const hc = navigator.hardwareConcurrency || 4;
        /** @private */
        this._scriptUrl = scriptUrl;
        /** @private */
        this._size = Math.max(1, Math.min(size || 4, Math.max(1, hc - 1)));
        /** @private @type {{worker: Worker, busy: boolean, ready: boolean, index: number}[]} */
        this._slots = [];
        /** @private @type {Array<() => void>} */
        this._queue = [];
        /** @private */
        this._seq = 0;
        /** @private @type {Array<(e: Error | null) => void>} */
        this._readyWaiters = [];
        /** @private @type {Error | null} */
        this._fatal = null;

        for (let i = 0; i < this._size; i++) {
            this._slots.push(this._spawnSlot(i));
        }
    }

    /** @private @param {number} index */
    _spawnSlot(index) {
        const worker = new Worker(this._scriptUrl, { name: `wisp-compute-${index}` });
        const slot = { worker, busy: false, ready: false, index };
        worker.addEventListener("message", (ev) => {
            const msg = ev.data || {};
            if (msg.type === "ready") {
                slot.ready = true;
                this._checkReady();
                this._drain();
            } else if (msg.type === "error" && msg.fatal) {
                this._fatal = new Error(msg.message || "worker failed to start");
                this._checkReady();
            }
        });
        worker.addEventListener("error", (ev) => {
            if (!slot.ready) {
                this._fatal = new Error(ev.message || "worker script error");
                this._checkReady();
            }
        });
        return slot;
    }

    /** @private Terminate a slot's worker (and any nested workers) and replace it. */
    _respawnSlot(slot) {
        try {
            slot.worker.terminate();
        } catch (err) {
            // ignore
        }
        const replacement = this._spawnSlot(slot.index);
        const pos = this._slots.indexOf(slot);
        if (pos >= 0) this._slots[pos] = replacement;
    }

    /** @private Start the next queued task if a ready, idle worker is available. */
    _drain() {
        while (this._queue.length && this._slots.some((s) => s.ready && !s.busy)) {
            const next = this._queue.shift();
            if (next) next();
        }
    }

    get size() {
        return this._size;
    }

    /** Workers that are not currently running a request. */
    get free() {
        return this._slots.filter((s) => s.ready && !s.busy).length;
    }

    /** @private */
    _checkReady() {
        if (this._fatal) {
            const err = this._fatal;
            this._readyWaiters.splice(0).forEach((fn) => fn(err));
            return;
        }
        if (this._slots.every((s) => s.ready)) {
            this._readyWaiters.splice(0).forEach((fn) => fn(null));
        }
    }

    /**
     * Resolves once every worker has instantiated RDKit.
     * @returns {Promise<void>}
     */
    ready() {
        if (this._fatal) return Promise.reject(this._fatal);
        if (this._slots.every((s) => s.ready)) return Promise.resolve();
        return new Promise((resolve, reject) => {
            this._readyWaiters.push((err) => (err ? reject(err) : resolve()));
        });
    }

    /**
     * Run one request on the next free worker.
     * @param {string} kind
     * @param {any} payload
     * @param {RunHandlers} [handlers]
     * @returns {Promise<any>}
     */
    run(kind, payload, handlers) {
        const signal = handlers && handlers.signal;
        if (signal && signal.aborted) return Promise.reject(makeAbortError());

        return new Promise((resolve, reject) => {
            let settled = false;
            /** @type {{worker: Worker, busy: boolean, ready: boolean, index: number} | null} */
            let activeSlot = null;
            /** @type {((ev: MessageEvent) => void) | null} */
            let onMessage = null;
            /** @type {((ev: ErrorEvent) => void) | null} */
            let onError = null;

            const cleanup = () => {
                if (signal) signal.removeEventListener("abort", onAbort);
                if (activeSlot && onMessage) activeSlot.worker.removeEventListener("message", onMessage);
                if (activeSlot && onError) activeSlot.worker.removeEventListener("error", onError);
            };

            const onAbort = () => {
                if (settled) return;
                settled = true;
                cleanup();
                const qIdx = this._queue.indexOf(start);
                if (qIdx >= 0) this._queue.splice(qIdx, 1);
                if (activeSlot) {
                    const slot = activeSlot;
                    activeSlot = null;
                    this._respawnSlot(slot);
                }
                reject(makeAbortError());
            };

            if (signal) signal.addEventListener("abort", onAbort, { once: true });

            const start = () => {
                if (settled) return;
                const slot = this._slots.find((s) => s.ready && !s.busy);
                if (!slot) {
                    this._queue.push(start);
                    return;
                }
                slot.busy = true;
                activeSlot = slot;
                const id = ++this._seq;

                onMessage = (ev) => {
                    const msg = ev.data || {};
                    if (msg.id !== id || settled) return;

                    if (msg.type === "progress") {
                        handlers?.onProgress?.(msg.stage, msg.fraction);
                        return;
                    }
                    if (msg.type === "log") {
                        handlers?.onLog?.(msg.line, msg.stream || "out");
                        return;
                    }

                    // Terminal message.
                    settled = true;
                    cleanup();
                    slot.busy = false;
                    activeSlot = null;
                    this._drain();

                    if (msg.type === "result") resolve(msg.payload);
                    else reject(new Error(msg.message || "worker error"));
                };

                onError = (ev) => {
                    if (settled) return;
                    settled = true;
                    cleanup();
                    activeSlot = null;
                    this._respawnSlot(slot);
                    reject(new Error(ev.message || "worker error"));
                };

                slot.worker.addEventListener("message", onMessage);
                slot.worker.addEventListener("error", onError);
                slot.worker.postMessage({ id, kind, payload });
            };
            start();
        });
    }

    terminate() {
        this._slots.forEach((s) => s.worker.terminate());
        this._slots = [];
    }
}
