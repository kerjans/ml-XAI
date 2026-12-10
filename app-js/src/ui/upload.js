/**
 * Dataset upload and column selection.
 *
 * Mirrors the Python app's drag-and-drop + GuessColumnsHandler flow, except
 * that the file is never sent anywhere: it is read with FileReader and
 * inspected by the compute worker in this same browser.
 *
 * Changing a column re-validates against the whole dataset, so the Dataset
 * panel always reflects the selection that Submit would actually run on.
 */

import { el, showTab } from "./shell.js";
import { setDatasetInfo, setValidation, setSelection, renderDataset } from "./dataset.js";

let currentText = "";
let currentFilename = "";
/** @type {any} */
let currentValidation = null;

/** The last job name we filled in, so we can tell ours from the user's. */
let autoFilledName = "";

/** @type {number | undefined} */
let validateTimer;
/** @type {{pool: import("../workers/pool.js").WorkerPool, onReady: () => void} | null} */
let uploadDeps = null;

/**
 * @param {object} deps
 * @param {import("../workers/pool.js").WorkerPool} deps.pool
 * @param {() => void} deps.onReady   called when the selection changes
 */
export function initUpload(deps) {
    uploadDeps = deps;
    const dropZone = el("datasetSetting");
    const status = el("file-status");

    const input = document.createElement("input");
    input.type = "file";
    input.accept = ".csv,.tsv,.smi,.sdf,.txt";
    input.style.display = "none";
    document.body.appendChild(input);

    el("file-button").addEventListener("click", () => input.click());
    input.addEventListener("change", () => {
        const file = input.files && input.files[0];
        if (file) readFile(file);
        // Reset so re-selecting an edited file with the same name still fires change.
        input.value = "";
    });

    dropZone.addEventListener("dragover", (ev) => {
        ev.preventDefault();
        dropZone.classList.add("dragover");
    });
    dropZone.addEventListener("dragleave", () => dropZone.classList.remove("dragover"));
    dropZone.addEventListener("drop", (ev) => {
        ev.preventDefault();
        dropZone.classList.remove("dragover");
        const file = ev.dataTransfer && ev.dataTransfer.files && ev.dataTransfer.files[0];
        if (file) readFile(file);
    });

    for (const id of ["smiles-column", "target-column"]) {
        el(id).addEventListener("change", () => {
            syncSelection();
            deps.onReady();
            scheduleValidation(deps.pool, deps.onReady);
        });
    }
    el("id-column").addEventListener("change", deps.onReady);

    /** @param {File} file */
    function readFile(file) {
        status.textContent = `reading ${file.name}…`;
        const reader = new FileReader();

        reader.onerror = () => {
            status.textContent = `could not read ${file.name}`;
        };

        reader.onload = async () => {
            await loadDatasetText(file.name, String(reader.result || ""));
        };

        reader.readAsText(file, "UTF-8");
    }
}

/**
 * Load an already-read CSV/SDF string (used by both file uploads and bundled
 * example datasets).
 * @param {string} filename
 * @param {string} text
 */
export async function loadDatasetText(filename, text) {
    if (!uploadDeps) return;
    const status = el("file-status");
    currentText = text;
    currentFilename = filename;

    // Python overwrote the job name on every upload, which throws away
    // a name the user typed. Overwrite only while the field still holds
    // what we put there, so loading a second file updates it but an
    // edited name survives.
    const nameInput = /** @type {HTMLInputElement} */ (el("name-column"));
    const base = filename.includes(".") ? filename.split(".").slice(0, -1).join(".") : filename;
    if (nameInput.value === "" || nameInput.value === autoFilledName) {
        nameInput.value = base;
        autoFilledName = base;
    }

    status.textContent = `inspecting ${filename}…`;
    try {
        const WISP = /** @type {any} */ (globalThis).WISP;
        const info = await uploadDeps.pool.run(WISP.REQ.GUESS_COLUMNS, { text: currentText });

        fillSelectors(info);
        currentValidation = info.validation || null;
        setDatasetInfo(info);
        syncSelection();
        syncGnnControl();
        renderDataset();
        showTab("panel-dataset");

        const usable = info.validation ? info.validation.usable : 0;
        status.textContent =
            `${filename} — ${info.format}, ${info.nRows} rows, ` +
            `${info.columns.length} columns, ${usable} usable`;
    } catch (err) {
        status.textContent = `could not parse ${filename}: ${err.message}`;
        currentValidation = null;
        clearSelectors();
        setDatasetInfo(null);
        syncGnnControl();
        renderDataset();
    }
    uploadDeps.onReady();
}

/** Push the dropdown values into the dataset panel's view of the selection. */
function syncSelection() {
    setSelection({
        smilesCol: /** @type {HTMLSelectElement} */ (el("smiles-column")).value,
        targetCol: /** @type {HTMLSelectElement} */ (el("target-column")).value,
    });
}

/** Disable the GNN toggle on classification tasks, where D-MPNN is not run. */
function syncGnnControl() {
    const gnn = /** @type {HTMLInputElement | null} */ (document.getElementById("use_gnn"));
    const note = document.getElementById("gnn-note");
    if (!gnn) return;
    const isClassification = Boolean(currentValidation && currentValidation.taskType === "classification");
    gnn.disabled = isClassification;
    if (note) note.hidden = !isClassification;
}

/**
 * Re-validate after a column change, debounced so dragging through a long
 * dropdown does not queue a validation per option.
 * @param {import("../workers/pool.js").WorkerPool} pool
 * @param {() => void} onReady
 */
function scheduleValidation(pool, onReady) {
    clearTimeout(validateTimer);
    validateTimer = setTimeout(async () => {
        const smilesCol = /** @type {HTMLSelectElement} */ (el("smiles-column")).value;
        const targetCol = /** @type {HTMLSelectElement} */ (el("target-column")).value;
        if (!currentText || !smilesCol || !targetCol) return;

        const status = el("file-status");
        try {
            const WISP = /** @type {any} */ (globalThis).WISP;
            const validation = await pool.run(WISP.REQ.VALIDATE_SELECTION, {
                text: currentText,
                smilesCol,
                targetCol,
            });
            currentValidation = validation;
            setValidation(validation);
            syncGnnControl();
            renderDataset();
            onReady();
            status.textContent =
                `${currentFilename} — ${validation.usable} usable of ${validation.total} rows`;
        } catch (err) {
            console.warn("Re-validation failed.", err);
        }
    }, 150);
}

/** @param {any} info */
function fillSelectors(info) {
    populate("id-column", [""].concat(info.columns), "");
    populate("smiles-column", info.smilesColumns.length ? info.smilesColumns : info.columns, info.smilesCol);
    populate("target-column", info.numericColumns.length ? info.numericColumns : info.columns, info.targetCol);
}

function clearSelectors() {
    for (const id of ["id-column", "smiles-column", "target-column"]) populate(id, [], null);
}

/**
 * @param {string} id
 * @param {string[]} options
 * @param {string | null} selected
 */
function populate(id, options, selected) {
    const select = /** @type {HTMLSelectElement} */ (el(id));
    select.textContent = "";
    for (const value of options) {
        const opt = document.createElement("option");
        opt.value = value;
        opt.textContent = value === "" ? "(none)" : value;
        select.appendChild(opt);
    }
    if (selected && options.includes(selected)) select.value = selected;
}

/** The current selection, or null if it is incomplete. */
export function currentSelection() {
    const smilesCol = /** @type {HTMLSelectElement} */ (el("smiles-column")).value;
    const targetCol = /** @type {HTMLSelectElement} */ (el("target-column")).value;
    const idCol = /** @type {HTMLSelectElement} */ (el("id-column")).value;
    const name = /** @type {HTMLInputElement} */ (el("name-column")).value;
    const gnn = /** @type {HTMLInputElement} */ (el("use_gnn"));

    if (!currentText || !smilesCol || !targetCol || smilesCol === targetCol) return null;
    if (currentValidation && currentValidation.usable === 0) return null;
    return {
        text: currentText,
        name,
        spec: {
            filename: currentFilename,
            smilesCol,
            targetCol,
            idCol,
            // Attributions are computed on demand now, a page at a time, so
            // there is nothing to skip. The worker still honours the flag:
            // tests/bench-endpoints.html sets it to compare model families
            // without paying for attributions it never looks at.
            skipAtomAttributions: false,
            useGnn: gnn ? gnn.checked && !gnn.disabled : false,
        },
    };
}
