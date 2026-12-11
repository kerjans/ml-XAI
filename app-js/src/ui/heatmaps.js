/**
 * Atom contribution gallery.
 *
 * Paginated 16 per page in 4 columns, with one shared colour bar — the same
 * layout as the Python gallery, except the molecules are rendered live by
 * RDKit.js instead of being 300x300 PNGs fetched from a server.
 *
 * The colour-scale rules are the real ones from plotting_helper.generate_heatmap:
 *   - vmax = 70th percentile of each molecule's max |attribution| (regression)
 *   - vmax = 0.7 fixed (classification)
 *   - vmin = -vmax, weights clipped into [vmin, vmax]
 *   - diverging #10384f -> white -> #9C0D38
 *
 * Not ported: RDKit's similarity-map Gaussian field. Atoms are highlighted
 * individually here, which reads cleanly but is not the same picture as the
 * Python version.
 *
 * Attributions are computed on demand, a page at a time, by
 * src/state/attributions.js — the whole-dataset pass cost 44s and nobody looks
 * at seventy pages. The dataset-wide colour scale comes from that module's
 * calibration sample rather than from every molecule, so it is fixed from the
 * first page onward and tiles never silently recolour.
 */

import { rdkit } from "../chem/rdkit.js";
import { renderContourMap } from "./contour.js";
import {
    downloadCsv,
    downloadSvg,
    downloadZip,
    exportButton,
    formatSvgMarkup,
    safeFilename,
} from "./export.js";

/* global d3 */

const PAGE_SIZE = 16;

const NEG = "#10384f";
const POS = "#9C0D38";

let currentPage = 0;
/** @type {any} */
let currentResult = null;
/** @type {any} */
let service = null;
/** Guards against a slow page landing after the user has moved on. */
let renderToken = 0;

/**
 * How attributions are drawn.
 *
 * "ball-render" colours a disc on each atom: honest about where the numbers
 * actually live, one per atom. "contour-map-render" treats them as samples of
 * a continuous field and draws filled contour bands, which is RDKit's
 * similarity-map idea and reads better as "this region matters".
 */
const RENDERERS = [
    { id: "contour-map-render", label: "Contour map",
      hint: "Attributions as a smoothed field, RDKit's similarity-map style" },
    { id: "ball-render", label: "Balls",
      hint: "A coloured disc per atom — closer to where the numbers actually live" },
];
const RENDERER_KEY = "wisp.heatmapRenderer";
let renderer = readRenderer();

function readRenderer() {
    try {
        const stored = localStorage.getItem(RENDERER_KEY);
        if (stored && RENDERERS.some((r) => r.id === stored)) return stored;
    } catch (err) {
        // Private browsing; the default is fine.
    }
    return "contour-map-render";
}

function writeRenderer(value) {
    renderer = value;
    try {
        localStorage.setItem(RENDERER_KEY, value);
    } catch (err) {
        /* not important enough to surface */
    }
}

/**
 * @param {any} result
 * @param {any} [attributionService]
 */
export function setHeatmapData(result, attributionService) {
    currentResult = result;
    service = attributionService || null;
    currentPage = 0;
}

export function renderHeatmaps() {
    const host = document.getElementById("panel-heatmaps");
    if (!host) return;
    host.textContent = "";

    const entries = (currentResult && currentResult.molecules) || [];
    if (!currentResult || !entries.length) {
        const p = document.createElement("p");
        p.className = "placeholder";
        p.textContent = "No atom contributions — select a finished job.";
        host.appendChild(p);
        return;
    }
    if (!service || !service.available) {
        const p = document.createElement("p");
        p.className = "placeholder";
        p.textContent = "Atom attributions are not available for this job.";
        host.appendChild(p);
        return;
    }

    const token = ++renderToken;
    const nPages = Math.max(1, Math.ceil(entries.length / PAGE_SIZE));
    currentPage = Math.min(currentPage, nPages - 1);
    const start = currentPage * PAGE_SIZE;
    const page = entries.slice(start, start + PAGE_SIZE);

    const title = document.createElement("p");
    title.className = "panel-title";
    title.textContent = `Atom contributions — ${entries.length} molecule(s)`;
    host.appendChild(title);

    // --- controls
    const bar = document.createElement("div");
    bar.className = "gallery-bar";

    const prev = document.createElement("button");
    prev.className = "nav-button";
    prev.textContent = "<";
    prev.disabled = currentPage === 0;
    prev.addEventListener("click", () => {
        currentPage = Math.max(0, currentPage - 1);
        renderHeatmaps();
    });

    const label = document.createElement("span");
    label.style.fontSize = "12px";
    label.textContent = `${currentPage + 1} / ${nPages}`;

    const next = document.createElement("button");
    next.className = "nav-button";
    next.textContent = ">";
    next.disabled = currentPage >= nPages - 1;
    next.addEventListener("click", () => {
        currentPage = Math.min(nPages - 1, currentPage + 1);
        renderHeatmaps();
    });

    const legend = document.createElement("div");
    legend.className = "legend-wrap";
    const lo = document.createElement("span");
    const swatch = document.createElement("div");
    swatch.className = "legend-bar";
    const hi = document.createElement("span");
    legend.append(lo, swatch, hi);

    const status = document.createElement("p");
    status.className = "gallery-status";

    const csvBtn = attributionsCsvButton(token, entries, status);
    const mapsBtn = mapsZipButton(token, entries, status);

    bar.append(prev, label, next, rendererMenu(), csvBtn, mapsBtn, legend);
    host.appendChild(bar);
    host.appendChild(status);

    // --- grid, drawn empty and filled in as attributions arrive
    const list = document.createElement("ul");
    list.className = "gallery";
    /** @type {Map<string, HTMLElement>} */
    const slots = new Map();
    for (const entry of page) {
        const li = tile(entry);
        slots.set(entry.id, li);
        list.appendChild(li);
    }
    host.appendChild(list);

    void fillPage(token, page, slots, { status, lo, hi });
}

const TIMER_ICON_SVG =
    '<svg class="export-timer-icon" viewBox="0 0 16 16" width="14" height="14" aria-hidden="true">' +
    '<path fill="currentColor" d="M6 1.5a.75.75 0 0 1 .75-.75h2.5a.75.75 0 0 1 0 1.5H8.75v1.04' +
    'a5.75 5.75 0 1 1-1.5 0V2.25H6.75A.75.75 0 0 1 6 1.5zm2 3.25a4.25 4.25 0 1 0 0 8.5' +
    ' 4.25 4.25 0 0 0 0-8.5zm0 1.5a.75.75 0 0 1 .75.75v2.19l1.28 1.28a.75.75 0 1 1-1.06 1.06' +
    'l-1.5-1.5A.75.75 0 0 1 7.25 9.5V7A.75.75 0 0 1 8 6.25z"/></svg>';

/**
 * Render one molecule's attribution map in the active renderer.
 * @param {{smiles: string, attributions: number[]}} spec
 * @param {number} vmax
 * @returns {string | null}
 */
function renderHeatmapMarkup(spec, vmax) {
    let markup = null;
    if (renderer === "contour-map-render") {
        markup = renderContourMap(spec, vmax, { width: 220, height: 180 });
    }
    // The contour renderer needs the drawing's own geometry and gives
    // up if it cannot recover it; fall back rather than show a gap.
    if (!markup) markup = renderMolecule(spec, vmax);
    return markup;
}

/**
 * Standalone colour-bar SVG included in the maps ZIP archive.
 * @param {number} vmax
 */
function buildLegendSvg(vmax) {
    const lo = (-vmax).toFixed(2);
    const hi = vmax.toFixed(2);
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n' +
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 240 48" width="240" height="48">\n' +
        '  <defs>\n' +
        '    <linearGradient id="scale" x1="0" y1="0" x2="1" y2="0">\n' +
        `      <stop offset="0%" stop-color="${NEG}"/>\n` +
        '      <stop offset="50%" stop-color="#ffffff"/>\n' +
        `      <stop offset="100%" stop-color="${POS}"/>\n` +
        '    </linearGradient>\n' +
        '  </defs>\n' +
        '  <rect x="0" y="0" width="240" height="48" fill="#ffffff"/>\n' +
        '  <rect x="20" y="10" width="200" height="14" rx="2" fill="url(#scale)" stroke="#ccd5e0"/>\n' +
        '  <g font-family="sans-serif" font-size="11" fill="#1c2733">\n' +
        `    <text x="20" y="38" text-anchor="start">${lo}</text>\n` +
        '    <text x="120" y="38" text-anchor="middle">0</text>\n' +
        `    <text x="220" y="38" text-anchor="end">${hi}</text>\n` +
        '  </g>\n' +
        '</svg>\n'
    );
}

/**
 * Ensure attributions for every molecule in the job with progress callbacks.
 */
async function ensureAllAttributions(jobResult, attrService, token, entries, labelSpan, status) {
    if (!attrService.scale) {
        await attrService.calibrate((done, total) => {
            if (currentResult !== jobResult || service !== attrService) return;
            labelSpan.textContent = `Calibrating ${done}/${total}…`;
            if (token === renderToken) {
                status.textContent = `calibrating the colour scale… ${done}/${total}`;
            }
        });
    }
    if (currentResult !== jobResult || service !== attrService) return null;

    const values = await attrService.ensure(
        entries.map((e) => e.id),
        (done, total) => {
            if (currentResult !== jobResult || service !== attrService) return;
            if (total) {
                labelSpan.textContent = `Computing ${done}/${total}…`;
                if (token === renderToken) {
                    status.textContent =
                        `computing attributions for export (${done}/${total})…`;
                }
            }
        }
    );
    if (currentResult !== jobResult || service !== attrService) return null;
    return values;
}

/**
 * Full-dataset attributions CSV export button with a timer warning icon.
 * Forces every molecule in the job to be attributed before downloading so
 * the CSV is always complete rather than silently partial.
 *
 * @param {number} token
 * @param {Array<{id: string, smiles: string}>} entries
 * @param {HTMLElement} status
 */
function attributionsCsvButton(token, entries, status) {
    const defaultLabel = "Download Attributions CSV";
    const labelSpan = document.createElement("span");
    labelSpan.textContent = defaultLabel;

    const btn = exportButton("", async () => {
        const jobResult = currentResult;
        const attrService = service;
        if (!attrService || !entries.length) return;

        btn.disabled = true;
        labelSpan.textContent = "Computing all…";
        try {
            const values = await ensureAllAttributions(
                jobResult,
                attrService,
                token,
                entries,
                labelSpan,
                status
            );
            if (!values) return;

            const rows = [];
            for (const entry of entries) {
                const vals = values.get(entry.id);
                if (!vals) continue;
                rows.push([
                    entry.id,
                    entry.smiles,
                    JSON.stringify(vals.map((v) => Number(v.toFixed(6)))),
                ]);
            }
            downloadCsv("atom_attributions.csv", ["id", "smiles", "attributions"], rows);

            if (token === renderToken && attrService.scale) {
                status.textContent =
                    `${attrService.count}/${attrService.total} molecules attributed so far · ` +
                    `scale from a ${attrService.scale.sampleSize}-molecule sample`;
            }
        } catch (err) {
            if (token === renderToken) {
                status.textContent =
                    "could not export attributions: " +
                    (err && err.message ? err.message : err);
            }
        } finally {
            btn.disabled = false;
            labelSpan.textContent = defaultLabel;
        }
    });

    btn.innerHTML = TIMER_ICON_SVG;
    btn.appendChild(labelSpan);
    btn.title =
        "Computes atom attributions for all molecules before exporting — " +
        "may take several minutes on large datasets";
    return btn;
}

/**
 * Full-dataset attribution maps ZIP export button with a timer warning icon.
 * Computes all molecules' attributions, renders each map as a standalone SVG
 * in the currently selected style (contour or balls) plus a colour-bar legend,
 * and downloads them in a single ZIP archive.
 *
 * @param {number} token
 * @param {Array<{id: string, smiles: string}>} entries
 * @param {HTMLElement} status
 */
function mapsZipButton(token, entries, status) {
    const defaultLabel = "Download Maps (ZIP)";
    const labelSpan = document.createElement("span");
    labelSpan.textContent = defaultLabel;

    const btn = exportButton("", async () => {
        const jobResult = currentResult;
        const attrService = service;
        if (!attrService || !entries.length) return;

        btn.disabled = true;
        labelSpan.textContent = "Computing all…";
        try {
            const values = await ensureAllAttributions(
                jobResult,
                attrService,
                token,
                entries,
                labelSpan,
                status
            );
            if (!values) return;

            const vmax = jobResult.taskType === "classification" ? 0.7 : attrService.scale.vmax;
            const files = [{ name: "legend.svg", content: buildLegendSvg(vmax) }];
            /** @type {Map<string, number>} */
            const seenNames = new Map();

            for (let i = 0; i < entries.length; i++) {
                if (currentResult !== jobResult || service !== attrService) return;
                const entry = entries[i];
                const attributions = values.get(entry.id);
                if (attributions) {
                    const markup = renderHeatmapMarkup({ smiles: entry.smiles, attributions }, vmax);
                    if (markup) {
                        const base = safeFilename(entry.id);
                        const count = (seenNames.get(base) || 0) + 1;
                        seenNames.set(base, count);
                        const fname =
                            count === 1
                                ? `${base}_attribution.svg`
                                : `${base}_${count}_attribution.svg`;
                        files.push({ name: fname, content: formatSvgMarkup(markup) });
                    }
                }
                if ((i + 1) % 8 === 0 || i === entries.length - 1) {
                    labelSpan.textContent = `Rendering ${i + 1}/${entries.length}…`;
                    if (token === renderToken) {
                        status.textContent = `rendering attribution maps (${i + 1}/${entries.length})…`;
                    }
                    await new Promise((r) => setTimeout(r, 0));
                }
            }

            if (currentResult !== jobResult || service !== attrService) return;
            downloadZip("atom_contribution_maps.zip", files);

            if (token === renderToken && attrService.scale) {
                status.textContent =
                    `${attrService.count}/${attrService.total} molecules attributed so far · ` +
                    `scale from a ${attrService.scale.sampleSize}-molecule sample`;
            }
        } catch (err) {
            if (token === renderToken) {
                status.textContent =
                    "could not export maps: " + (err && err.message ? err.message : err);
            }
        } finally {
            btn.disabled = false;
            labelSpan.textContent = defaultLabel;
        }
    });

    btn.innerHTML = TIMER_ICON_SVG;
    btn.appendChild(labelSpan);
    btn.title =
        "Computes atom attributions for all molecules and downloads every map as a standalone SVG " +
        "inside a ZIP archive (with colour-bar legend) — may take several minutes on large datasets";
    return btn;
}

/**
 * The renderer choice, behind a gear.
 *
 * It is a small, rarely-changed decision, so it does not earn a control that
 * sits on screen permanently; a popover keeps the bar to what the user
 * actually operates — the pagination and the colour scale.
 */
function rendererMenu() {
    const wrap = document.createElement("div");
    wrap.className = "gear-wrap";

    const button = document.createElement("button");
    button.className = "gear-button";
    button.type = "button";
    button.title = "Rendering options";
    button.setAttribute("aria-label", "Rendering options");
    button.setAttribute("aria-haspopup", "true");
    button.setAttribute("aria-expanded", "false");
    button.innerHTML =
        '<svg viewBox="0 0 16 16" width="15" height="15" aria-hidden="true">' +
        '<path fill="currentColor" d="M8 10.2a2.2 2.2 0 1 1 0-4.4 2.2 2.2 0 0 1 0 4.4zm5.6-1.4' +
        ' .0-1.6 1.3-1a.4.4 0 0 0 .1-.5l-1.2-2.1a.4.4 0 0 0-.5-.2l-1.5.6a5.6 5.6 0 0 0-1.4-.8' +
        'l-.2-1.6a.4.4 0 0 0-.4-.3H7.2a.4.4 0 0 0-.4.3l-.2 1.6c-.5.2-1 .5-1.4.8l-1.5-.6a.4.4 0' +
        ' 0 0-.5.2L2 5.7a.4.4 0 0 0 .1.5l1.3 1a6.3 6.3 0 0 0 0 1.6l-1.3 1a.4.4 0 0 0-.1.5l1.2 ' +
        '2.1c.1.2.3.3.5.2l1.5-.6c.4.3.9.6 1.4.8l.2 1.6c0 .2.2.3.4.3h2.4c.2 0 .4-.1.4-.3l.2-1.6' +
        'c.5-.2 1-.5 1.4-.8l1.5.6c.2.1.4 0 .5-.2l1.2-2.1a.4.4 0 0 0-.1-.5l-1.3-1z"/></svg>';
    wrap.appendChild(button);

    const menu = document.createElement("div");
    menu.className = "gear-menu";
    menu.hidden = true;

    const heading = document.createElement("p");
    heading.className = "gear-heading";
    heading.textContent = "Render attributions as";
    menu.appendChild(heading);

    for (const option of RENDERERS) {
        const row = document.createElement("label");
        row.className = "gear-option";

        const radio = document.createElement("input");
        radio.type = "radio";
        radio.name = "wisp-renderer";
        radio.value = option.id;
        radio.checked = option.id === renderer;
        radio.addEventListener("change", () => {
            if (!radio.checked) return;
            writeRenderer(option.id);
            renderHeatmaps();
        });

        const text = document.createElement("span");
        text.innerHTML =
            `<strong>${option.label}</strong><br><span class="gear-hint">${option.hint}</span>`;

        row.append(radio, text);
        menu.appendChild(row);
    }
    wrap.appendChild(menu);

    const close = () => {
        menu.hidden = true;
        button.setAttribute("aria-expanded", "false");
        document.removeEventListener("click", onDocument, true);
        document.removeEventListener("keydown", onKey, true);
    };
    const onDocument = (ev) => {
        if (!wrap.contains(ev.target)) close();
    };
    const onKey = (ev) => {
        if (ev.key === "Escape") close();
    };

    button.addEventListener("click", (ev) => {
        ev.stopPropagation();
        if (menu.hidden) {
            menu.hidden = false;
            button.setAttribute("aria-expanded", "true");
            document.addEventListener("click", onDocument, true);
            document.addEventListener("keydown", onKey, true);
        } else {
            close();
        }
    });

    return wrap;
}

/**
 * Compute this page's attributions and draw them.
 *
 * Calibration happens once per job and is reported separately, because the
 * first page is the only one that waits for it and a silent few seconds looks
 * like a hang.
 */
async function fillPage(token, page, slots, els) {
    const live = () => token === renderToken;

    try {
        if (!service.scale) {
            els.status.textContent = "calibrating the colour scale…";
            await service.calibrate((done, total) => {
                if (live()) {
                    els.status.textContent = `calibrating the colour scale… ${done}/${total}`;
                }
            });
        }
        if (!live()) return;

        const vmax = currentResult.taskType === "classification" ? 0.7 : service.scale.vmax;
        els.lo.textContent = (-vmax).toFixed(2);
        els.hi.textContent = vmax.toFixed(2);

        const pending = page.filter((e) => !service.peek(e.id)).length;
        if (pending) els.status.textContent = `attributing ${pending} molecule(s)…`;

        const values = await service.ensure(
            page.map((e) => e.id),
            (done, total) => {
                if (live() && total) els.status.textContent = `attributing ${done}/${total}…`;
            }
        );
        if (!live()) return;

        for (const entry of page) {
            const li = slots.get(entry.id);
            const attributions = values.get(entry.id);
            if (!li || !attributions) continue;
            const figure = li.querySelector(".zoomable");
            if (!figure) continue;
            const spec = { smiles: entry.smiles, attributions };
            const markup = renderHeatmapMarkup(spec, vmax);
            figure.innerHTML = markup || "<p style='font-size:11px'>could not render</p>";
            const dl = li.querySelector(".tile-download");
            if (dl && markup) {
                dl.hidden = false;
                dl.onclick = () => downloadSvg(`${safeFilename(entry.id)}_attribution.svg`, markup);
            }
        }

        els.status.textContent =
            `${service.count}/${service.total} molecules attributed so far · ` +
            `scale from a ${service.scale.sampleSize}-molecule sample`;
    } catch (err) {
        if (live()) {
            els.status.textContent =
                "could not attribute this page: " + (err && err.message ? err.message : err);
        }
    }
}

/**
 * Per-atom colours for one molecule.
 *
 * Port of GetSimilarityMapFromWeightsWithScale, including the part that is
 * easy to mistake for a flourish and is not. Within a molecule the colour
 * spans that molecule's own range, which is what RDKit's similarity maps do;
 * on its own that would make a molecule with tiny attributions look exactly as
 * vivid as one with large ones, and the gallery would be unreadable across
 * molecules. So each endpoint colour is first faded toward white in proportion
 * to how far this molecule reaches relative to the dataset-wide scale:
 *
 *     scale = clamp(this_extreme / overall_extreme, 0, 1)
 *     colour = colour * scale + white * (1 - scale)
 *
 * A molecule whose attributions are all small comes out pale, a molecule that
 * reaches the dataset extreme comes out saturated, and the two are comparable
 * side by side. WISP's own source cites rdkit#7937 for this.
 *
 * @param {number[]} attributions
 * @param {number} vmax dataset-wide scale
 * @returns {string[]} one CSS colour per atom
 */
function moleculeColors(attributions, vmax) {
    const vmin = -vmax;
    const clipped = attributions.map((v) => Math.max(vmin, Math.min(vmax, v || 0)));
    if (!clipped.length) return [];

    const thisMax = Math.max(...clipped);
    const thisMin = Math.min(...clipped);
    const clamp01 = (x) => Math.max(0, Math.min(1, x));

    const scaleMin = vmin === 0 ? 0 : clamp01(thisMin / vmin);
    const scaleMax = vmax === 0 ? 0 : clamp01(thisMax / vmax);

    const negColor = d3.interpolateRgb("#ffffff", NEG)(scaleMin);
    const posColor = d3.interpolateRgb("#ffffff", POS)(scaleMax);

    const maxAbs = Math.max(Math.abs(thisMin), Math.abs(thisMax)) || 1;
    return clipped.map((value) => {
        const t = value / maxAbs;
        return t < 0
            ? d3.interpolateRgb(negColor, "#ffffff")(1 + t)
            : d3.interpolateRgb("#ffffff", posColor)(t);
    });
}

/**
 * One gallery cell, drawn before its attributions exist.
 * @param {{id: string, smiles: string}} entry
 */
function tile(entry) {
    const li = document.createElement("li");

    const figure = document.createElement("div");
    figure.className = "zoomable";
    const waiting = document.createElement("div");
    waiting.className = "tile-waiting";
    figure.appendChild(waiting);
    li.appendChild(figure);

    const footer = document.createElement("div");
    footer.className = "tile-foot";

    const id = document.createElement("div");
    id.className = "mol-id";
    id.textContent = entry.id;

    const dl = document.createElement("button");
    dl.type = "button";
    dl.className = "tile-download";
    dl.textContent = "↓ SVG";
    dl.title = "Download molecule heatmap as SVG";
    dl.hidden = true;

    footer.append(id, dl);
    li.appendChild(footer);

    return li;
}

/**
 * Draw one molecule with per-atom highlight colours.
 *
 * MinimalLib's get_svg_with_highlights takes a stringified options object. The
 * exact key names are not in the shipped typings, so this tries the documented
 * shape and falls back to a plain depiction if the call throws or returns
 * nothing usable.
 *
 * @param {{smiles: string, attributions: number[]}} entry
 * @param {number} vmax
 * @returns {string | null}
 */
function renderMolecule(entry, vmax) {
    const RDKit = rdkit();
    if (!RDKit) return null;

    let mol = null;
    try {
        mol = RDKit.get_mol(entry.smiles);
        if (!mol || !mol.is_valid()) return null;

        // plotting_helper.generate_heatmap bails on anything smaller, because
        // RDKit's similarity map needs at least a bond to draw against.
        if (mol.get_num_atoms() < 2) return null;

        const n = Math.min(entry.attributions.length, mol.get_num_atoms());
        const palette = moleculeColors(entry.attributions.slice(0, n), vmax);
        /** @type {number[]} */
        const atoms = [];
        /** @type {Record<string, number[]>} */
        const colors = {};
        for (let i = 0; i < n; i++) {
            atoms.push(i);
            const rgb = d3.color(palette[i]);
            colors[i] = rgb ? [rgb.r / 255, rgb.g / 255, rgb.b / 255] : [1, 1, 1];
        }

        try {
            const svg = mol.get_svg_with_highlights(
                JSON.stringify({
                    width: 220,
                    height: 180,
                    atoms,
                    highlightAtomColors: colors,
                    highlightRadius: 0.38,
                    addStereoAnnotation: false,
                })
            );
            if (svg && svg.indexOf("<svg") >= 0) return svg;
        } catch (err) {
            // fall through to the plain depiction
        }

        return mol.get_svg(220, 180);
    } catch (err) {
        return null;
    } finally {
        if (mol && mol.delete) mol.delete();
    }
}
