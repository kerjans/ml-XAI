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
 */

export class WorkerPool {
    /**
     * @param {URL | string} scriptUrl
     * @param {number} [size]
     */
    constructor(scriptUrl, size) {
        const hc = navigator.hardwareConcurrency || 4;
        /** @private */
        this._size = Math.max(1, Math.min(size || 4, Math.max(1, hc - 1)));
        /** @private @type {{worker: Worker, busy: boolean, ready: boolean}[]} */
        this._slots = [];
        /** @private @type {Array<() => void>} */
        this._queue = [];
        /** @private */
        this._seq = 0;
        /** @private @type {Array<(e: Error | null) => void>} */
        this._readyWaiters = [];
        /** @private @type {Error | null} */
        this._fatal = null;

        /** @private @type {((payload: any) => Promise<any>) | null} */
        this._delegateHandler = null;

        for (let i = 0; i < this._size; i++) {
            const worker = new Worker(scriptUrl, { name: `wisp-compute-${i}` });
            const slot = { worker, busy: false, ready: false };
            worker.addEventListener("message", (ev) => {
                const msg = ev.data || {};
                if (msg.type === "ready") {
                    slot.ready = true;
                    this._checkReady();
                } else if (msg.type === "delegate") {
                    this._handleDelegate(slot, msg);
                } else if (msg.type === "error" && msg.fatal) {
                    this._fatal = new Error(msg.message || "worker failed to start");
                    this._checkReady();
                }
            });
            worker.addEventListener("error", (ev) => {
                this._fatal = new Error(ev.message || "worker script error");
                this._checkReady();
            });
            this._slots.push(slot);
        }
    }

    get size() {
        return this._size;
    }

    /** Workers that are not currently running a request. */
    get free() {
        return this._slots.filter((s) => !s.busy).length;
    }

    /**
     * Handle work a worker wants run elsewhere in the pool.
     *
     * The handler is called on the main thread and may use `run()` to spread
     * the work over the idle workers. Its result is posted back to the worker
     * that asked. A handler that returns null means "do it yourself", which is
     * what happens when there is nothing free to help.
     *
     * @param {(payload: any) => Promise<any>} handler
     */
    onDelegate(handler) {
        this._delegateHandler = handler;
    }

    /** @private */
    async _handleDelegate(slot, msg) {
        let payload = null;
        let error = null;
        try {
            if (this._delegateHandler) payload = await this._delegateHandler(msg.payload);
        } catch (err) {
            error = err && err.message ? err.message : String(err);
        }
        slot.worker.postMessage({
            type: "delegateResult",
            requestId: msg.requestId,
            payload,
            error,
        });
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
        return new Promise((resolve, reject) => {
            const start = () => {
                const slot = this._slots.find((s) => !s.busy);
                if (!slot) {
                    this._queue.push(start);
                    return;
                }
                slot.busy = true;
                const id = ++this._seq;

                /** @param {MessageEvent} ev */
                const onMessage = (ev) => {
                    const msg = ev.data || {};
                    if (msg.id !== id) return;

                    if (msg.type === "progress") {
                        handlers?.onProgress?.(msg.stage, msg.fraction);
                        return;
                    }
                    if (msg.type === "log") {
                        handlers?.onLog?.(msg.line, msg.stream || "out");
                        return;
                    }

                    // Terminal message.
                    slot.worker.removeEventListener("message", onMessage);
                    slot.busy = false;
                    const next = this._queue.shift();
                    if (next) next();

                    if (msg.type === "result") resolve(msg.payload);
                    else reject(new Error(msg.message || "worker error"));
                };

                slot.worker.addEventListener("message", onMessage);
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
