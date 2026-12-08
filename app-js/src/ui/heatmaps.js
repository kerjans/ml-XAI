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
import { mockBanner } from "./shell.js";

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

    if (currentResult.mock) {
        host.appendChild(
            mockBanner(
                "Phase 0: molecules and atom counts are real; the attribution values are fabricated. " +
                    "The real mutation-based attributor lands in phase 4."
            )
        );
    }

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
 * Map an attribution to a colour through a two-slope diverging scale.
 * @param {number} value
 * @param {number} vmax
 */
function colorFor(value, vmax) {
    const clipped = Math.max(-vmax, Math.min(vmax, value || 0));
    const t = vmax === 0 ? 0.5 : (clipped + vmax) / (2 * vmax);
    return t < 0.5
        ? d3.interpolateRgb(NEG, "#ffffff")(t * 2)
        : d3.interpolateRgb("#ffffff", POS)((t - 0.5) * 2);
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

        const n = Math.min(entry.attributions.length, mol.get_num_atoms());
        /** @type {number[]} */
        const atoms = [];
        /** @type {Record<string, number[]>} */
        const colors = {};
        for (let i = 0; i < n; i++) {
            atoms.push(i);
            const rgb = d3.color(colorFor(entry.attributions[i], vmax));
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
