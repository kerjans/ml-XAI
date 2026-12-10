/**
 * Application entry point.
 *
 * Wiring only: the shell, the worker pool, the upload form, the job list, and
 * the result panels. No chemistry and no numerics live here.
 */

import { loadRDKit } from "./chem/rdkit.js";
import { WorkerPool } from "./workers/pool.js";
import { AttributionService } from "./state/attributions.js";
import * as db from "./state/db.js";
import * as jobsStore from "./state/jobs.js";
import { initShell, onTabShown, showTab, el, placeholder } from "./ui/shell.js";
import { initUpload, currentSelection, loadDatasetText } from "./ui/upload.js";
import { renderJobList, setSelected } from "./ui/joblist.js";
import { renderModels, renderEvaluation, renderImportance, renderWisp, clearWisp } from "./ui/panels.js";
import { renderMMPOverview } from "./ui/mmp.js";
import { setHeatmapData, renderHeatmaps } from "./ui/heatmaps.js";
import { renderDataset, setSampleLoader } from "./ui/dataset.js";
import { showAboutModal } from "./ui/about.js";

const WORKER_URL = new URL("./workers/compute.worker.js", import.meta.url);

/** @type {WorkerPool} */
let pool;
/** @type {AttributionService} */
let attributions;

/** @type {string | null} */
let selectedJobId = null;
/** In-flight jobs, keyed by job id, so the user can cancel them. @type {Map<string, AbortController>} */
const activeJobs = new Map();

async function main() {
    initShell();
    const status = el("engine-status");

    pool = new WorkerPool(WORKER_URL, 4);
    attributions = new AttributionService({ pool });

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

    initUpload({ pool, onReady: refreshSubmitState });
    setSampleLoader(loadDatasetText);
    const aboutBtn = document.getElementById("about-button");
    if (aboutBtn) aboutBtn.addEventListener("click", showAboutModal);
    const refresh = initJobListWiring();
    el("submit-button").addEventListener("click", () => submit(refresh));

    onTabShown((panelId) => {
        if (panelId === "panel-heatmaps") renderHeatmaps();
        if (panelId === "panel-dataset") renderDataset();
    });

    await jobsStore.recoverInterrupted();
    await refresh();
    resetPanels();
    renderDataset();
}

function initJobListWiring() {
    const refresh = () => renderJobList(deps);
    const deps = {
        onSelect: (jobId) => void selectJob(jobId),
        onCancel: (jobId) => {
            const controller = activeJobs.get(jobId);
            if (controller) controller.abort();
        },
        onDelete: async (jobId) => {
            const controller = activeJobs.get(jobId);
            if (controller) controller.abort();
            await jobsStore.destroy(jobId);
            if (selectedJobId === jobId) {
                selectedJobId = null;
                setSelected(null);
                await attributions.load("", null, null);
                resetPanels();
            }
            await refresh();
        },
    };
    el("refresh-jobs").addEventListener("click", () => void refresh());
    return refresh;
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
    const controller = new AbortController();
    activeJobs.set(job.id, controller);

    try {
        const result = await pool.run(
            WISP.REQ.RUN_JOB,
            { text: selection.text, spec: selection.spec },
            {
                signal: controller.signal,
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
        if (err && err.name === "AbortError") {
            const existing = await jobsStore.load(job.id);
            if (existing) {
                job.status = "cancelled";
                job.logOut.push("Job cancelled by user.");
                await jobsStore.save(job);
            }
            await refresh();
        } else {
            job.status = "failed";
            job.logErr.push(String(err && err.message ? err.message : err));
            await jobsStore.save(job);
            await refresh();
            console.error("Job failed.", err);
        }
    } finally {
        activeJobs.delete(job.id);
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

    // Attributions are computed on demand, so the service is pointed at the
    // job and the panels pull from it as the user opens them.
    await attributions.load(jobId, result, artifacts.attributions);

    renderModels(result);
    renderEvaluation(result);
    renderImportance(result);
    renderWisp(result, attributions);
    renderMMPOverview(result.mmpOverview || []);
    setHeatmapData(result, attributions);

    // Only render the gallery if its tab is already open; otherwise the tab
    // hook will do it on first view.
    const panel = document.getElementById("panel-heatmaps");
    if (panel && panel.classList.contains("active")) renderHeatmaps();
}

/** @param {string} [message] */
function resetPanels(message) {
    const text = message || "Select a finished job to see its results.";
    clearWisp();
    for (const id of ["panel-models", "panel-evaluation", "panel-importance", "panel-wisp", "panel-heatmaps"]) {
        placeholder(id, text);
    }
    renderMMPOverview([]);
    setHeatmapData(null, null);
}

/** Exposed for debugging in the console. */
/** @type {any} */ (globalThis).wispDebug = {
    get pool() {
        return pool;
    },
    get attributions() {
        return attributions;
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
