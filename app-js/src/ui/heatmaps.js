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
 * Not yet ported (phase 4): RDKit's similarity-map Gaussian field. Atoms are
 * highlighted individually here, which reads cleanly but is not the same
 * picture as the Python version.
 */

import { rdkit } from "../chem/rdkit.js";

/* global d3 */

const PAGE_SIZE = 16;

const NEG = "#10384f";
const POS = "#9C0D38";

let currentPage = 0;
/** @type {any} */
let currentResult = null;

/** @param {any} result */
export function setHeatmapData(result) {
    currentResult = result;
    currentPage = 0;
}

export function renderHeatmaps() {
    const host = document.getElementById("panel-heatmaps");
    if (!host) return;
    host.textContent = "";

    if (!currentResult || !currentResult.heatmaps || !currentResult.heatmaps.length) {
        const p = document.createElement("p");
        p.className = "placeholder";
        p.textContent = "No atom contributions — select a finished job.";
        host.appendChild(p);
        return;
    }

    const entries = currentResult.heatmaps;
    const nPages = Math.max(1, Math.ceil(entries.length / PAGE_SIZE));
    currentPage = Math.min(currentPage, nPages - 1);

    const title = document.createElement("p");
    title.className = "panel-title";
    title.textContent = `Atom contributions — ${entries.length} molecule(s)`;
    host.appendChild(title);

    const vmax = computeVmax(entries, currentResult.taskType);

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
    lo.textContent = (-vmax).toFixed(2);
    const swatch = document.createElement("div");
    swatch.className = "legend-bar";
    const hi = document.createElement("span");
    hi.textContent = vmax.toFixed(2);
    legend.append(lo, swatch, hi);

    bar.append(prev, label, next, legend);
    host.appendChild(bar);

    // --- grid
    const list = document.createElement("ul");
    list.className = "gallery";

    const start = currentPage * PAGE_SIZE;
    for (const entry of entries.slice(start, start + PAGE_SIZE)) {
        list.appendChild(tile(entry, vmax));
    }
    host.appendChild(list);
}

/**
 * vmax exactly as the Python version computes it.
 * @param {Array<{attributions: number[]}>} entries
 * @param {string} taskType
 */
function computeVmax(entries, taskType) {
    if (taskType === "classification") return 0.7;
    const perMolMax = entries.map((e) =>
        e.attributions.length ? Math.max(...e.attributions.map((v) => Math.abs(v || 0))) : 0
    );
    const v = d3.quantile(perMolMax.slice().sort(d3.ascending), 0.7);
    return v && v > 0 ? v : 1;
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
 * @param {{id: string, smiles: string, attributions: number[]}} entry
 * @param {number} vmax
 */
function tile(entry, vmax) {
    const li = document.createElement("li");

    const figure = document.createElement("div");
    figure.className = "zoomable";
    figure.innerHTML = renderMolecule(entry, vmax) || "<p style='font-size:11px'>could not render</p>";
    li.appendChild(figure);

    const id = document.createElement("div");
    id.className = "mol-id";
    id.textContent = entry.id;
    li.appendChild(id);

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
