/**
 * The shared hover card.
 *
 * The MMP ridgeline has always shown the molecules behind a point on hover,
 * and it is the single most useful thing in that chart: a dot at Δ = −2.1
 * means nothing until you can see which pair it is. The evaluation and
 * Δ-attribution plots had the same dots and no such affordance, and the
 * feature importance panel named descriptors (`BCUT2D_MWHI`, `PEOE_VSA6`)
 * without saying what any of them measure.
 *
 * This is that behaviour, factored out so all four use the same card, the same
 * placement logic and the same element.
 */

import { smilesToSvg } from "../chem/rdkit.js";

/* global d3 */

/** Depictions are cached: hovering back and forth should not re-render. */
const depictionCache = new Map();
const CACHE_LIMIT = 400;

/** @returns {HTMLElement} the single shared tooltip element */
function element() {
    let el = document.getElementById("tooltip");
    if (!el) {
        el = document.createElement("div");
        el.id = "tooltip";
        document.body.appendChild(el);
    }
    return el;
}

/**
 * A molecule depiction, cached by SMILES and size.
 * @param {string} smiles
 * @param {number} size
 */
export function depiction(smiles, size) {
    if (!smiles) return "";
    const key = size + "|" + smiles;
    const hit = depictionCache.get(key);
    if (hit !== undefined) return hit;

    const svg = smilesToSvg(smiles, { width: size, height: size }) || "";
    // A plain cap rather than an LRU: these are cheap to rebuild, and the
    // point is only to stop a long session growing without bound.
    if (depictionCache.size > CACHE_LIMIT) depictionCache.clear();
    depictionCache.set(key, svg);
    return svg;
}

/**
 * Show the card at the pointer.
 * @param {MouseEvent} event
 * @param {string} html
 */
export function show(event, html) {
    const el = element();
    el.innerHTML = html;
    el.style.opacity = "1";
    place(event);
}

/** Keep the card beside the pointer and inside the window. */
export function place(event) {
    const el = element();
    const pad = 14;
    const box = el.getBoundingClientRect();

    let left = event.pageX + pad;
    let top = event.pageY - 20;

    // Flip to the other side rather than letting the card run off screen.
    const overflowRight = left + box.width - window.scrollX > window.innerWidth;
    if (overflowRight) left = event.pageX - box.width - pad;
    const overflowBottom = top + box.height - window.scrollY > window.innerHeight;
    if (overflowBottom) top = Math.max(window.scrollY + 4, event.pageY - box.height - pad);

    el.style.left = `${Math.max(4, left)}px`;
    el.style.top = `${top}px`;
}

export function hide() {
    element().style.opacity = "0";
}

/**
 * Wire a d3 selection so hovering shows `content(datum)`.
 *
 * The radius grows on hover, which is what the MMP chart does and is worth
 * keeping: with hundreds of overlapping dots you need to see which one the
 * card is actually describing.
 *
 * @param {any} selection d3 selection of circles
 * @param {(d: any) => string} content returns the card's HTML
 * @param {{radius?: number, hoverRadius?: number, color?: string}} [opts]
 */
export function attach(selection, content, opts) {
    const o = opts || {};
    const radius = o.radius === undefined ? 3 : o.radius;
    const hoverRadius = o.hoverRadius === undefined ? radius * 2 : o.hoverRadius;
    const hoverColor = o.color || "#9C0D38";

    selection
        .style("cursor", "pointer")
        .on("mouseover", function (event, d) {
            const self = d3.select(this);
            self.attr("data-fill", self.attr("fill"))
                .transition()
                .duration(120)
                .attr("r", hoverRadius)
                .attr("fill", hoverColor)
                .attr("fill-opacity", 1);
            show(event, content(d));
        })
        .on("mousemove", (event) => place(event))
        .on("mouseout", function () {
            const self = d3.select(this);
            self.transition()
                .duration(120)
                .attr("r", radius)
                .attr("fill", self.attr("data-fill"))
                .attr("fill-opacity", 0.45);
            hide();
        });
}

/**
 * Card markup for a single molecule.
 * @param {{id?: string, smiles: string}} mol
 * @param {Array<[string, string]>} rows label/value pairs shown above it
 */
export function moleculeCard(mol, rows) {
    const lines = (rows || [])
        .map(
            ([label, value]) =>
                `<div class="hc-row"><span>${escapeHtml(label)}</span><b>${escapeHtml(value)}</b></div>`
        )
        .join("");
    const svg = depiction(mol.smiles, 150);
    return (
        (mol.id ? `<p class="hc-title">${escapeHtml(String(mol.id))}</p>` : "") +
        lines +
        `<div class="hc-mol">${svg || escapeHtml(mol.smiles)}</div>`
    );
}

/**
 * Card markup for a matched pair, drawn as molecule 1 ⇒ molecule 2.
 * @param {{smiles1: string, smiles2: string}} pair
 * @param {Array<[string, string]>} rows
 */
export function pairCard(pair, rows) {
    const lines = (rows || [])
        .map(
            ([label, value]) =>
                `<div class="hc-row"><span>${escapeHtml(label)}</span><b>${escapeHtml(value)}</b></div>`
        )
        .join("");
    const left = depiction(pair.smiles1, 140);
    const right = depiction(pair.smiles2, 140);
    return (
        lines +
        `<div class="hc-pair">${left}<span class="mmp-arrow">&rArr;</span>${right}</div>`
    );
}

export function escapeHtml(s) {
    return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
}
