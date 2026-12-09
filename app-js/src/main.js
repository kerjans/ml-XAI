/**
 * Application entry point.
 *
 * Wiring only: the shell, the worker pool, the upload form, the job list, and
 * the result panels. No chemistry and no numerics live here.
 */

import { loadRDKit } from "./chem/rdkit.js";
import { WorkerPool } from "./workers/pool.js";
import * as db from "./state/db.js";
import * as jobsStore from "./state/jobs.js";
import { initShell, onTabShown, showTab, el, placeholder } from "./ui/shell.js";
import { initUpload, currentSelection } from "./ui/upload.js";
import { renderJobList, setSelected } from "./ui/joblist.js";
import { renderModels, renderEvaluation, renderImportance, renderWisp } from "./ui/panels.js";
import { renderMMPOverview } from "./ui/mmp.js";
import { setHeatmapData, renderHeatmaps } from "./ui/heatmaps.js";
import { renderDataset } from "./ui/dataset.js";

const WORKER_URL = new URL("./workers/compute.worker.js", import.meta.url);

/** @type {WorkerPool} */
let pool;

/** @type {string | null} */
let selectedJobId = null;

async function main() {
    initShell();
    const status = el("engine-status");

    pool = new WorkerPool(WORKER_URL, 4);

    // The main thread needs RDKit only for depiction; the workers each load
    // their own instance for the heavy work.
    const [rdkitResult] = await Promise.allSettled([loadRDKit(), pool.ready()]);

    try {
        await pool.ready();
        const probe = await pool.run(/** @type {any} */ (globalThis).WISP.REQ.PING, {});
        status.textContent = `RDKit ${probe.version} · ${pool.size} worker(s)`;
    } catch (err) {
        status.textContent = "engine failed to start — see console";
        console.error("Compute pool failed to start.", err);
        placeholder("panel-jobs", "The compute engine did not start. Check the console.");
        return;
    }

    if (rdkitResult.status === "rejected") {
        console.warn("RDKit failed to load on the main thread; depiction will be unavailable.", rdkitResult.reason);
    }

    pool.onDelegate(handleDelegate);
    initUpload({ pool, onReady: refreshSubmitState });
    const refresh = initJobListWiring();
    el("submit-button").addEventListener("click", () => submit(refresh));

    onTabShown((panelId) => {
        if (panelId === "panel-heatmaps") renderHeatmaps();
        if (panelId === "panel-dataset") renderDataset();
    });

    await refresh();
    resetPanels();
    renderDataset();
}

/**
 * Run work a job worker asked to spread over the rest of the pool.
 *
 * The job itself occupies one worker from start to finish, so the others sit
 * idle while the longest stage — atom attribution, around 80% of a run — grinds
 * through one molecule at a time. This hands those molecules to the free
 * workers and stitches the results back together in order.
 *
 * Returning null means "no help available", and the asking worker falls back to
 * doing it itself.
 *
 * @param {any} payload
 */
async function handleDelegate(payload) {
    if (!payload || payload.kind !== "attribute") return null;

    const molecules = payload.molecules || [];
    // One worker is busy running the job that asked.
    const helpers = Math.min(pool.free, pool.size - 1);
    if (helpers < 1 || molecules.length < 2) return null;

    const WISP = /** @type {any} */ (globalThis).WISP;
    const sliceSize = Math.ceil(molecules.length / helpers);
    const slices = [];
    for (let start = 0; start < molecules.length; start += sliceSize) {
        slices.push(molecules.slice(start, start + sliceSize));
    }

    const results = await Promise.all(
        slices.map((slice) =>
            pool.run(WISP.REQ.ATTRIBUTE, {
                model: payload.model,
                featureName: payload.featureName,
                molecules: slice,
            })
        )
    );

    /** @type {number[][]} */
    const attributions = [];
    for (const part of results) attributions.push(...part);
    return { attributions, workers: slices.length };
}

function initJobListWiring() {
    const deps = { onSelect: (jobId) => void selectJob(jobId) };
    el("refresh-jobs").addEventListener("click", () => void renderJobList(deps));
    return () => renderJobList(deps);
}

function refreshSubmitState() {
    const button = /** @type {HTMLButtonElement} */ (el("submit-button"));
    button.disabled = currentSelection() === null;
}

/** @param {() => Promise<void>} refresh */
async function submit(refresh) {
    const selection = currentSelection();
    if (!selection) return;

    const button = /** @type {HTMLButtonElement} */ (el("submit-button"));
    button.disabled = true;

    const job = jobsStore.create(selection.name, selection.spec);
    await jobsStore.save(job);
    await db.put("datasets", { jobId: job.id, filename: selection.spec.filename, text: selection.text });
    await refresh();
    showTab("panel-jobs");

    const WISP = /** @type {any} */ (globalThis).WISP;

    try {
        const result = await pool.run(
            WISP.REQ.RUN_JOB,
            { text: selection.text, spec: selection.spec },
            {
                onProgress: (stage, fraction) => {
                    job.progress = { stage, fraction };
                    void jobsStore.save(job).then(refresh);
                },
                onLog: (line, stream) => {
                    (stream === "err" ? job.logErr : job.logOut).push(line);
                },
            }
        );

        await db.putArtifacts(job.id, { result });
        job.status = "done";
        job.progress = { stage: "done", fraction: 1 };
        await jobsStore.save(job);
        await refresh();
        await selectJob(job.id);
    } catch (err) {
        job.status = "failed";
        job.logErr.push(String(err && err.message ? err.message : err));
        await jobsStore.save(job);
        await refresh();
        console.error("Job failed.", err);
    } finally {
        refreshSubmitState();
    }
}

/** @param {string} jobId */
async function selectJob(jobId) {
    selectedJobId = jobId;
    setSelected(jobId);

    const artifacts = await db.artifactsFor(jobId);
    const result = artifacts.result;

    if (!result) {
        resetPanels("This job has no results yet.");
        return;
    }

    renderModels(result);
    renderEvaluation(result);
    renderImportance(result);
    renderWisp(result);
    renderMMPOverview(result.mmpOverview || []);
    setHeatmapData(result);

    // Only render the gallery if its tab is already open; otherwise the tab
    // hook will do it on first view.
    const panel = document.getElementById("panel-heatmaps");
    if (panel && panel.classList.contains("active")) renderHeatmaps();
}

/** @param {string} [message] */
function resetPanels(message) {
    const text = message || "Select a finished job to see its results.";
    for (const id of ["panel-models", "panel-evaluation", "panel-importance", "panel-wisp", "panel-heatmaps"]) {
        placeholder(id, text);
    }
    renderMMPOverview([]);
    setHeatmapData(null);
}

/** Exposed for debugging in the console. */
/** @type {any} */ (globalThis).wispDebug = {
    get pool() {
        return pool;
    },
    get selectedJobId() {
        return selectedJobId;
    },
    jobsStore,
    db,
};

main().catch((err) => {
    console.error("Startup failed.", err);
    const status = document.getElementById("engine-status");
    if (status) status.textContent = "startup failed — see console";
});
