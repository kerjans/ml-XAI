/**
 * Job list panel.
 *
 * Same behaviour as the Python UI: one row per job with its timestamp, name
 * and short hash, a status label, and "log"/"err" buttons that open the
 * captured output in the modal. The err button is styled active whenever there
 * is any stderr, and a job with stderr displays as "failed" regardless of its
 * recorded status.
 */

import * as jobsStore from "../state/jobs.js";
import { el, showOverlay } from "./shell.js";

/** @type {string | null} */
let selectedId = null;

/**
 * @param {object} deps
 * @param {(jobId: string) => void} deps.onSelect
 * @param {(jobId: string) => void} [deps.onCancel]
 * @param {(jobId: string) => void} [deps.onDelete]
 */
export async function renderJobList(deps) {
    const host = el("job-list");
    const jobs = await jobsStore.list();

    host.textContent = "";

    if (!jobs.length) {
        const p = document.createElement("p");
        p.className = "placeholder";
        p.textContent = "No jobs yet — load a dataset and press Submit.";
        host.appendChild(p);
        return;
    }

    for (const job of jobs) {
        host.appendChild(jobRow(job, deps));
    }
}

/**
 * @param {import("../state/jobs.js").Job} job
 * @param {{onSelect: (jobId: string) => void, onCancel?: (jobId: string) => void, onDelete?: (jobId: string) => void}} deps
 */
function jobRow(job, deps) {
    const row = document.createElement("div");
    row.className = "job-row";

    const { stamp, hash } = jobsStore.idParts(job.id);
    const status = jobsStore.displayStatus(job);

    const open = document.createElement("button");
    open.className = "job-buttons";
    if (job.id === selectedId) open.classList.add("active-job-button");

    const date = document.createElement("span");
    date.className = "job-date";
    date.textContent = stamp;
    const name = document.createElement("span");
    name.className = "job-name";
    name.textContent = job.name;
    const hashSpan = document.createElement("span");
    hashSpan.className = "job-date";
    hashSpan.textContent = " " + hash;

    open.append(date, name, hashSpan);
    open.addEventListener("click", () => {
        selectedId = job.id;
        for (const b of document.querySelectorAll(".job-buttons")) {
            b.classList.remove("active-job-button");
        }
        open.classList.add("active-job-button");
        deps.onSelect(job.id);
    });

    const statusLabel = document.createElement("span");
    statusLabel.className = "job-status";
    statusLabel.dataset.status = status;
    statusLabel.textContent = status === "running" ? job.progress.stage || "running" : status;

    const logBtn = document.createElement("button");
    logBtn.className = "logButton";
    logBtn.textContent = "log";
    logBtn.addEventListener("click", () => showOverlay(`${job.name} — stdout`, (job.logOut || []).join("\n")));

    const errBtn = document.createElement("button");
    const hasErrors = (job.logErr || []).length > 0;
    errBtn.className = hasErrors ? "errButton-active" : "errButton-inactive";
    errBtn.textContent = "err";
    errBtn.addEventListener("click", () => showOverlay(`${job.name} — stderr`, (job.logErr || []).join("\n")));

    row.append(open, statusLabel, logBtn, errBtn);

    if (status === "running" && deps.onCancel) {
        const cancelBtn = document.createElement("button");
        cancelBtn.className = "cancelButton";
        cancelBtn.textContent = "cancel";
        cancelBtn.title = "Cancel running job";
        cancelBtn.addEventListener("click", () => {
            cancelBtn.disabled = true;
            deps.onCancel(job.id);
        });
        row.appendChild(cancelBtn);
    } else if (status !== "running" && deps.onDelete) {
        const deleteBtn = document.createElement("button");
        deleteBtn.className = "deleteButton";
        deleteBtn.textContent = "delete";
        deleteBtn.title = "Delete job and its stored results";
        deleteBtn.addEventListener("click", () => {
            deleteBtn.disabled = true;
            deps.onDelete(job.id);
        });
        row.appendChild(deleteBtn);
    }

    if (status === "running") {
        const bar = document.createElement("div");
        bar.className = "progress";
        const fill = document.createElement("span");
        fill.style.width = `${Math.round((job.progress.fraction || 0) * 100)}%`;
        bar.appendChild(fill);
        row.appendChild(bar);
    }

    return row;
}

/** @param {string | null} id */
export function setSelected(id) {
    selectedId = id;
}
