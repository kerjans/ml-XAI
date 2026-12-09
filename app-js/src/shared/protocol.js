/*
 * Worker message protocol — the single source of truth for both sides.
 *
 * This file is a *classic* script, not an ES module, on purpose: the main
 * thread loads it with a <script> tag and the compute worker loads the very
 * same file with importScripts(). Both end up with a `WISP` global, so the
 * constants cannot drift apart without a build step.
 *
 * The request kinds deliberately mirror the HTTP handlers of the Python app
 * (WISP/app/app.py), so the UI and the compute side can be ported separately.
 */
(function (scope) {
    "use strict";

    const WISP = (scope.WISP = scope.WISP || {});

    /** Main thread -> worker. */
    WISP.REQ = {
        PING: "ping",
        GUESS_COLUMNS: "guessColumns",
        VALIDATE_SELECTION: "validateSelection",
        RUN_JOB: "runJob",
        /** Attribute a slice of molecules with an already-trained model. */
        ATTRIBUTE: "attribute",
    };

    /** Worker -> main thread. */
    WISP.RES = {
        READY: "ready",
        PROGRESS: "progress",
        LOG: "log",
        RESULT: "result",
        ERROR: "error",
        /**
         * A worker asking the main thread to run work on the *other* pool
         * workers. A job occupies one worker for its whole life, so the only
         * way for it to use the idle ones is to ask the thread that owns them.
         */
        DELEGATE: "delegate",
    };

    /** Main thread -> worker, answering a DELEGATE. */
    WISP.DELEGATE_RESULT = "delegateResult";

    /** Pipeline stages, named as in the Python LogStep output. */
    WISP.STAGES = [
        "Standardization",
        "Train Model",
        "Calc Atom Attributions",
        "Generating Heatmaps",
        "Creating MMPs",
        "Predict on MMPs",
    ];

    /** Attribution methods and their plot colours (WISP/WISP.py). */
    WISP.ATTRIBUTIONS = {
        ATOM: { key: "Atom Attributions", color: "#10384f" },
        SHAP: { key: "SHAP Attributions", color: "#9C0D38" },
        RDKIT: { key: "RDKit Attributions", color: "#758ECD" },
    };

    /** Matches the Python job id format: <timestamp>__<hex>. */
    WISP.makeJobId = function makeJobId(now) {
        const d = now || new Date();
        const p = (n) => String(n).padStart(2, "0");
        const stamp = [
            d.getFullYear(),
            p(d.getMonth() + 1),
            p(d.getDate()),
            p(d.getHours()),
            p(d.getMinutes()),
            p(d.getSeconds()),
        ].join("_");
        let hex = "";
        if (scope.crypto && scope.crypto.getRandomValues) {
            const bytes = new Uint8Array(16);
            scope.crypto.getRandomValues(bytes);
            hex = Array.from(bytes, (b) => b.toString(16).padStart(2, "0")).join("");
        } else {
            hex = Math.random().toString(16).slice(2).padEnd(32, "0");
        }
        return stamp + "__" + hex;
    };
})(self);
