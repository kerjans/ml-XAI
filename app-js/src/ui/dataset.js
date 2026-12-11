/**
 * Dataset panel: what was parsed, what will actually be used, and a preview.
 *
 * The Python UI had a `// TODO: trigger dataset preview from here : )` in
 * ui.js and never showed the user anything before submitting. Running a
 * multi-minute pipeline on a silently mis-detected column is the single
 * easiest way to waste someone's afternoon, so this panel exists to make the
 * selection and its consequences visible first.
 */

import { smilesToSvg } from "../chem/rdkit.js";
import { noteBanner } from "./shell.js";

/** @type {any} */
let info = null;
/** @type {any} */
let validation = null;
/** @type {{smilesCol: string, targetCol: string}} */
let selection = { smilesCol: "", targetCol: "" };
/** @type {((filename: string, text: string) => Promise<void>) | null} */
let onLoadSample = null;

const SAMPLES = [
    {
        file: "delaney_sample.csv",
        title: "Delaney Solubility (ESOL)",
        badge: "Regression · 250 molecules",
        desc: "Measured aqueous log-solubility (logS) — classic quick benchmark with many matched pairs.",
    },
    {
        file: "crippen_sample.csv",
        title: "Crippen logP (Paper I)",
        badge: "Regression · 250 molecules",
        desc: "Additive lipophilicity benchmark used in Digital Discovery Part I to validate WISP locality.",
    },
    {
        file: "ames_sample.csv",
        title: "AMES Mutagenicity (Paper II)",
        badge: "Classification · 250 molecules",
        desc: "Binary mutagenicity endpoint from Digital Discovery Part II.",
    },
];

/** @param {(filename: string, text: string) => Promise<void>} handler */
export function setSampleLoader(handler) {
    onLoadSample = handler;
}

/** @param {any} next */
export function setDatasetInfo(next) {
    info = next;
    validation = next ? next.validation : null;
    if (next) selection = { smilesCol: next.smilesCol, targetCol: next.targetCol };
}

/** @param {any} next */
export function setValidation(next) {
    validation = next;
}

/** @param {{smilesCol: string, targetCol: string}} next */
export function setSelection(next) {
    selection = next;
}

export function renderDataset() {
    const host = document.getElementById("panel-dataset");
    if (!host) return;
    host.textContent = "";

    if (!info) {
        const title = document.createElement("p");
        title.className = "panel-title";
        title.textContent = "Welcome to WISP-WEB";
        host.appendChild(title);

        const intro = document.createElement("p");
        intro.className = "welcome-intro";
        intro.textContent =
            "Drop a CSV, TSV, or SDF file in the sidebar to begin — everything runs locally in your " +
            "browser and no data is uploaded. Or load one of the bundled examples below:";
        host.appendChild(intro);

        const grid = document.createElement("div");
        grid.className = "sample-grid";
        for (const sample of SAMPLES) {
            const card = document.createElement("button");
            card.type = "button";
            card.className = "sample-card";

            const h = document.createElement("span");
            h.className = "sample-title";
            h.textContent = sample.title;

            const badge = document.createElement("span");
            badge.className = "sample-badge";
            badge.textContent = sample.badge;

            const desc = document.createElement("span");
            desc.className = "sample-desc";
            desc.textContent = sample.desc;

            card.append(h, badge, desc);
            card.addEventListener("click", async () => {
                if (!onLoadSample) return;
                card.disabled = true;
                try {
                    const url = new URL(`../../assets/samples/${sample.file}`, import.meta.url);
                    const resp = await fetch(url);
                    if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
                    const text = await resp.text();
                    await onLoadSample(sample.file, text);
                } catch (err) {
                    card.disabled = false;
                    host.appendChild(noteBanner(`Could not load ${sample.file}: ${err.message}`));
                }
            });
            grid.appendChild(card);
        }
        host.appendChild(grid);
        return;
    }

    const title = document.createElement("p");
    title.className = "panel-title";
    title.textContent = "Dataset";
    host.appendChild(title);

    host.appendChild(statsRow());

    for (const warning of warnings()) {
        host.appendChild(noteBanner(warning));
    }

    host.appendChild(thumbnails());
    host.appendChild(previewTable());
}

/** @returns {string[]} */
function warnings() {
    const out = [];
    if (!validation) return out;

    const { total, validSmiles, numericTarget, usable, willDownsample, maxRows } = validation;

    if (usable === 0) {
        out.push(
            "No row has both a parseable SMILES and a numeric target with the current column " +
                "selection. Check the SMILES and Target dropdowns."
        );
    } else if (usable < total) {
        const dropped = total - usable;
        out.push(
            `${dropped} of ${total} row(s) will be dropped: ` +
                `${total - validSmiles} with an unparseable SMILES, ` +
                `${total - numericTarget} with a non-numeric target.`
        );
    }

    if (willDownsample) {
        out.push(`More than ${maxRows} usable rows — the run will be downsampled to ${maxRows}, as the Python app did.`);
    }

    if (info && info.failedRecords) {
        out.push(`${info.failedRecords} SDF record(s) could not be parsed and were skipped.`);
    }

    return out;
}

function statsRow() {
    const wrap = document.createElement("div");
    wrap.style.display = "flex";
    wrap.style.flexWrap = "wrap";
    wrap.style.gap = "10px";
    wrap.style.marginBottom = "14px";

    const pct = (n, d) => (d ? `${Math.round((n / d) * 100)}%` : "—");

    /** @type {Array<[string, string]>} */
    const cells = [
        ["format", info.format],
        ["rows parsed", String(info.nRows)],
        ["columns", String(info.columns.length)],
    ];

    if (validation) {
        cells.push(
            ["SMILES column", selection.smilesCol || "—"],
            ["valid SMILES", `${validation.validSmiles} (${pct(validation.validSmiles, validation.total)})`],
            ["target column", selection.targetCol || "—"],
            ["numeric target", `${validation.numericTarget} (${pct(validation.numericTarget, validation.total)})`],
            ["usable rows", String(validation.usable)],
            ["task type", validation.taskType]
        );
    }

    for (const [label, value] of cells) {
        wrap.appendChild(statCell(label, value));
    }
    return wrap;
}

/**
 * @param {string} label
 * @param {string} value
 */
function statCell(label, value) {
    const cell = document.createElement("div");
    cell.style.background = "#fff";
    cell.style.borderRadius = "4px";
    cell.style.padding = "8px 12px";
    cell.style.minWidth = "110px";

    const l = document.createElement("div");
    l.style.fontSize = "11px";
    l.style.opacity = "0.7";
    l.textContent = label;

    const v = document.createElement("div");
    v.style.fontWeight = "700";
    v.style.fontSize = "14px";
    v.style.marginTop = "2px";
    v.textContent = value;

    cell.append(l, v);
    return cell;
}

/** A strip of rendered molecules from the preview rows. */
function thumbnails() {
    const wrap = document.createElement("div");
    const smilesCol = selection.smilesCol;
    if (!smilesCol || !info.preview) return wrap;

    const heading = document.createElement("p");
    heading.style.fontSize = "12px";
    heading.style.opacity = "0.75";
    heading.style.marginBottom = "6px";
    heading.textContent = `First molecules from "${smilesCol}"`;
    wrap.appendChild(heading);

    const strip = document.createElement("div");
    strip.style.display = "flex";
    strip.style.flexWrap = "wrap";
    strip.style.gap = "8px";
    strip.style.marginBottom = "16px";

    let shown = 0;
    for (const row of info.preview.rows) {
        if (shown >= 6) break;
        const svg = smilesToSvg(String(row[smilesCol] || ""), { width: 140, height: 110 });
        if (!svg) continue;
        const tile = document.createElement("div");
        tile.style.background = "#fff";
        tile.style.borderRadius = "4px";
        tile.style.padding = "4px";
        tile.className = "zoomable";
        tile.innerHTML = svg;
        strip.appendChild(tile);
        shown++;
    }

    if (shown === 0) {
        const none = document.createElement("p");
        none.className = "placeholder";
        none.textContent = "None of the preview rows parsed as molecules.";
        wrap.appendChild(none);
        return wrap;
    }

    wrap.appendChild(strip);
    return wrap;
}

function previewTable() {
    const wrap = document.createElement("div");
    wrap.style.overflowX = "auto";

    const heading = document.createElement("p");
    heading.style.fontSize = "12px";
    heading.style.opacity = "0.75";
    heading.style.marginBottom = "6px";
    heading.textContent = `First ${info.preview.rows.length} of ${info.nRows} rows`;
    wrap.appendChild(heading);

    const table = document.createElement("table");
    table.className = "perf";

    const head = document.createElement("tr");
    for (const col of info.preview.columns) {
        const th = document.createElement("th");
        th.textContent = col;
        if (col === selection.smilesCol) th.textContent = col + "  (SMILES)";
        if (col === selection.targetCol) th.textContent = col + "  (target)";
        if (col === selection.smilesCol || col === selection.targetCol) {
            th.style.background = "#2c63e7";
        }
        head.appendChild(th);
    }
    table.appendChild(head);

    for (const row of info.preview.rows) {
        const tr = document.createElement("tr");
        for (const col of info.preview.columns) {
            const td = document.createElement("td");
            const value = row[col] == null ? "" : String(row[col]);
            td.textContent = value.length > 60 ? value.slice(0, 57) + "…" : value;
            td.style.whiteSpace = "nowrap";
            if (col === selection.smilesCol || col === selection.targetCol) {
                td.style.fontWeight = "700";
            }
            tr.appendChild(td);
        }
        table.appendChild(tr);
    }

    wrap.appendChild(table);
    return wrap;
}
