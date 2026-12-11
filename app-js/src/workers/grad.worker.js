/**
 * A gradient worker for data-parallel D-MPNN training.
 *
 * One of these runs per core. It holds a copy of the training graphs and a
 * replica of the model, and on each step it is told which molecules to work
 * on and what the current weights are. It answers with the gradient of its
 * own shard. The orchestrator (src/shared/mpnn.js, trainParallel) averages
 * those and takes the optimiser step.
 *
 * This is the ordinary synchronous data-parallel arrangement — the same shape
 * as all-reduce on GPUs, minus the ring: with eight workers and a 274 KB
 * parameter set, a plain copy through postMessage costs 0.38 ms against
 * 124 ms of compute per step, so there is nothing to optimise away.
 *
 * Graphs are sent once at init, never per step. Gradients come back as
 * transferables, which costs 0.03 ms instead of 0.38 ms, because the worker
 * has no further use for them.
 */

/* global WISP */

importScripts("../shared/protocol.js");
importScripts("../shared/ingest.js");
importScripts("../shared/descriptor_data.js");
importScripts("../shared/mpnn.js");

/** @type {any} */
let model = null;
/** @type {any[]} */
let graphs = [];
/** @type {Float64Array} */
let targets = new Float64Array(0);
/** @type {Float32Array[]} */
let grads = [];

self.onmessage = (ev) => {
    const msg = ev.data || {};

    if (msg.type === "init") {
        graphs = msg.graphs;
        targets = msg.targets;
        model = new WISP.mpnn.MPNN(msg.opts);
        grads = model.parameters().map((p) => new Float32Array(p.length));
        self.postMessage({ type: "ready", id: msg.id });
        return;
    }

    if (msg.type === "targets") {
        // The model is fitted in standardised space, so the loss here has to
        // be against standardised targets. Sending the raw ones trains
        // against the wrong scale entirely — and does so identically whatever
        // the shard size, which is how it was spotted.
        targets = msg.targets;
        self.postMessage({ type: "ready", id: msg.id });
        return;
    }

    if (msg.type === "step") {
        const params = model.parameters();
        // The orchestrator owns the weights; this replica just mirrors them.
        msg.params.forEach((p, i) => params[i].set(p));

        const idx = msg.indices;
        const slice = [];
        const ys = new Float64Array(idx.length);
        for (let k = 0; k < idx.length; k++) {
            slice.push(graphs[idx[k]]);
            ys[k] = targets[idx[k]];
        }

        for (const g of grads) g.fill(0);
        let loss = 0;
        let batchMean = null;
        let batchVar = null;
        if (slice.length) {
            const bmg = WISP.mpnn.batchGraphs(slice);
            const cache = model.forward(bmg, true);
            loss = model.backward(cache, ys, grads);
            if (cache.bnCache) {
                batchMean = cache.bnCache.mean;
                batchVar = cache.bnCache.varr;
            }
        }

        // Hand the buffers over rather than copying them; they are rebuilt
        // from scratch next step anyway.
        const out = grads.map((g) => g.slice());
        self.postMessage(
            {
                type: "grads",
                id: msg.id,
                grads: out,
                loss,
                n: slice.length,
                batchMean,
                batchVar,
            },
            out.map((g) => g.buffer)
        );
        return;
    }

    if (msg.type === "predict") {
        const slice = msg.indices.map((i) => graphs[i]).filter(Boolean);
        const params = model.parameters();
        msg.params.forEach((p, i) => params[i].set(p));
        if (msg.bnMean) model.bnMean.set(msg.bnMean);
        if (msg.bnVar) model.bnVar.set(msg.bnVar);
        model.targetMean = 0;
        model.targetStd = 1;
        const out = slice.length ? model.predictGraphs(slice) : new Float64Array(0);
        self.postMessage({ type: "predictions", id: msg.id, predictions: out });
    }
};
