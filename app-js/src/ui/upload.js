/**
 * Dataset upload and column selection.
 *
 * Mirrors the Python app's drag-and-drop + GuessColumnsHandler flow, except
 * that the file is never sent anywhere: it is read with FileReader and
 * inspected by the compute worker in this same browser.
 */

import { el } from "./shell.js";

/** The text of the currently loaded file. */
let currentText = "";
let currentFilename = "";

/**
 * @param {object} deps
 * @param {import("../workers/pool.js").WorkerPool} deps.pool
 * @param {() => void} deps.onReady   called when a valid selection exists
 */
export function initUpload(deps) {
    const dropZone = el("datasetSetting");
    const button = el("file-button");
    const status = el("file-status");

    // Hidden input for the click path.
    const input = document.createElement("input");
    input.type = "file";
    input.accept = ".csv,.tsv,.smi,.sdf,.txt";
    input.style.display = "none";
    document.body.appendChild(input);

    button.addEventListener("click", () => input.click());
    input.addEventListener("change", () => {
        const file = input.files && input.files[0];
        if (file) readFile(file);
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
        el(id).addEventListener("change", deps.onReady);
    }

    /** @param {File} file */
    function readFile(file) {
        status.textContent = `reading ${file.name}…`;
        const reader = new FileReader();
        reader.onerror = () => {
            status.textContent = `could not read ${file.name}`;
        };
        reader.onload = async () => {
            currentText = String(reader.result || "");
            currentFilename = file.name;

            // Prefill the job name from the filename, minus its extension.
            const nameInput = /** @type {HTMLInputElement} */ (el("name-column"));
            const base = file.name.includes(".")
                ? file.name.split(".").slice(0, -1).join(".")
                : file.name;
            if (!nameInput.value) nameInput.value = base;

            status.textContent = `inspecting ${file.name}…`;
            try {
                const WISP = /** @type {any} */ (globalThis).WISP;
                const info = await deps.pool.run(WISP.REQ.GUESS_COLUMNS, { text: currentText });
                fillSelectors(info);
                status.textContent =
                    `${file.name} — ${info.format}, ${info.nRows} rows, ` +
                    `${info.columns.length} columns`;
            } catch (err) {
                status.textContent = `could not parse ${file.name}: ${err.message}`;
                clearSelectors();
            }
            deps.onReady();
        };
        reader.readAsText(file, "UTF-8");
    }
}

/** @param {any} info */
function fillSelectors(info) {
    // Python put every column in the ID list with a blank first entry, only the
    // sniffed SMILES columns in the SMILES list, and the numeric ones in target.
    populate("id-column", [""].concat(info.columns), "");
    populate("smiles-column", info.smilesColumns.length ? info.smilesColumns : info.columns, info.smilesCol);
    populate("target-column", info.floatColumns.length ? info.floatColumns : info.columns, info.targetCol);
}

function clearSelectors() {
    for (const id of ["id-column", "smiles-column", "target-column"]) {
        populate(id, [], null);
    }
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
    const skip = /** @type {HTMLInputElement} */ (el("skip_aa")).checked;

    if (!currentText || !smilesCol || !targetCol) return null;
    return {
        text: currentText,
        name,
        spec: {
            filename: currentFilename,
            smilesCol,
            targetCol,
            idCol,
            skipAtomAttributions: skip,
        },
    };
}
