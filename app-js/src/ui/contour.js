/**
 * Contour-map rendering of atom attributions.
 *
 * The ball renderer colours a disc on each atom. That is honest about where
 * the numbers live — one per atom — but it reads as a set of isolated dots and
 * gives no sense of a region of the molecule mattering. RDKit's similarity
 * maps instead treat the attributions as samples of a continuous field: a
 * Gaussian is placed on each atom, scaled by that atom's value, the sum is
 * evaluated on a grid, and the result is drawn as filled contour bands.
 *
 * This is a port of that idea (`Chem.Draw.SimilarityMaps`), done in the
 * browser with d3's marching squares.
 *
 * ## Lining the field up with the drawing
 *
 * The field has to sit exactly under the molecule, which means knowing where
 * RDKit put each atom on its canvas. RDKit.js will not tell us directly, and
 * the molblock is in molecule units, not pixels.
 *
 * The drawing itself gives it away. Every bond is emitted as
 * `<path class='bond-3 atom-5 atom-6' d='M x,y L x,y'>`, and for a bond
 * between two unlabelled atoms those endpoints are the atom centres in pixel
 * space. Matching those against the molblock coordinates gives an
 * over-determined system for an affine transform with uniform scale and a
 * flipped y, which is solved by least squares.
 *
 * Two kinds of endpoint have to be kept out of the fit: the second line of a
 * double or aromatic bond, which is offset sideways, and any bond touching a
 * labelled atom, whose line stops short to leave room for the text. The first
 * is handled by taking only the first path per bond id and then rejecting
 * outliers; the second by only using carbon-carbon bonds. Measured over a
 * range of molecules this lands within 0.05 px.
 */

import { rdkit } from "../chem/rdkit.js";

/* global d3 */

/** Grid spacing in pixels. Smaller is smoother and quadratically slower. */
const GRID_STEP = 3;

/** Number of filled bands either side of zero. */
const LEVELS = 6;

/**
 * Gaussian width, as a multiple of the median bond length.
 * RDKit uses 0.3 of a bond length for atom-centred weights; the same value
 * here gives blobs that merge across a ring without washing the whole
 * molecule out.
 */
const SIGMA_BONDS = 0.35;

const NEG = "#10384f";
const POS = "#9C0D38";

/**
 * Draw one molecule with its attributions as a contour field.
 *
 * @param {{smiles: string, attributions: number[]}} entry
 * @param {number} vmax dataset-wide scale, as the ball renderer uses
 * @param {{width?: number, height?: number}} [opts]
 * @returns {string | null} SVG markup, or null if it could not be drawn
 */
export function renderContourMap(entry, vmax, opts) {
    const RDKit = rdkit();
    if (!RDKit) return null;

    const width = (opts && opts.width) || 220;
    const height = (opts && opts.height) || 180;

    let mol = null;
    try {
        mol = RDKit.get_mol(entry.smiles);
        if (!mol || !mol.is_valid()) return null;
        if (mol.get_num_atoms() < 2) return null;

        // Fix one conformer, so the molblock and the drawing agree.
        mol.set_new_coords();
        const molblock = mol.get_molblock();
        const svg = mol.get_svg(width, height);
        if (!svg || svg.indexOf("<svg") < 0) return null;

        const geom = parseMolblock(molblock);
        if (!geom || geom.atoms.length < 2) return null;

        const transform = recoverTransform(svg, geom);
        if (!transform) return null;

        const field = buildField(geom, transform, entry.attributions, width, height);
        if (!field) return null;

        return injectContours(svg, field, vmax, width, height);
    } catch (err) {
        return null;
    } finally {
        if (mol && mol.delete) mol.delete();
    }
}

/**
 * Atom coordinates and bonds from a V2000 molblock.
 * Deliberately local rather than going through shared/molblock.js: only the
 * coordinates matter here, and that module is about editing, not geometry.
 */
function parseMolblock(molblock) {
    const lines = molblock.split("\n");
    if (lines.length < 4) return null;
    const nAtoms = parseInt(lines[3].slice(0, 3), 10);
    const nBonds = parseInt(lines[3].slice(3, 6), 10);
    if (!Number.isFinite(nAtoms) || nAtoms < 1) return null;

    const atoms = [];
    for (let i = 0; i < nAtoms; i++) {
        const line = lines[4 + i];
        if (!line) return null;
        atoms.push({
            x: parseFloat(line.slice(0, 10)),
            y: parseFloat(line.slice(10, 20)),
            symbol: line.slice(31, 34).trim(),
        });
    }

    const bonds = [];
    for (let i = 0; i < nBonds; i++) {
        const line = lines[4 + nAtoms + i];
        if (!line) break;
        bonds.push({
            a: parseInt(line.slice(0, 3), 10) - 1,
            b: parseInt(line.slice(3, 6), 10) - 1,
        });
    }
    return { atoms, bonds };
}

/**
 * Recover px = s·x + tx, py = −s·y + ty from the drawing's own bond paths.
 * @returns {{s: number, tx: number, ty: number} | null}
 */
function recoverTransform(svg, geom) {
    const re = /<path class='bond-(\d+) atom-(\d+) atom-(\d+)'[^>]*?d='M ([\d.-]+),([\d.-]+) L ([\d.-]+),([\d.-]+)'/g;
    const seen = new Set();
    let observations = [];
    let m;

    while ((m = re.exec(svg))) {
        const bond = +m[1];
        const i = +m[2];
        const j = +m[3];
        if (seen.has(bond)) continue; // skip the second line of a double bond
        seen.add(bond);
        const ai = geom.atoms[i];
        const aj = geom.atoms[j];
        // A labelled atom's bond stops short of the centre to clear the text.
        if (!ai || !aj || ai.symbol !== "C" || aj.symbol !== "C") continue;
        observations.push({ atom: i, px: +m[4], py: +m[5] });
        observations.push({ atom: j, px: +m[6], py: +m[7] });
    }
    if (observations.length < 4) return null;

    const solve = (list) => {
        const n = list.length;
        let sxx = 0, sx = 0, spx = 0, sxpx = 0, syy = 0, sy = 0, spy = 0, sypy = 0;
        for (const o of list) {
            const X = geom.atoms[o.atom].x;
            const Y = -geom.atoms[o.atom].y;
            sxx += X * X; sx += X; spx += o.px; sxpx += X * o.px;
            syy += Y * Y; sy += Y; spy += o.py; sypy += Y * o.py;
        }
        const dx = n * sxx - sx * sx;
        const dy = n * syy - sy * sy;
        if (!dx || !dy) return null;
        const a = (n * sxpx - sx * spx) / dx;
        const c = (n * sypy - sy * spy) / dy;
        return { a, tx: (spx - a * sx) / n, c, ty: (spy - c * sy) / n };
    };

    let fit = solve(observations);
    if (!fit) return null;

    // Reject whatever the first pass could not explain, then refit.
    for (let pass = 0; pass < 3; pass++) {
        const residuals = observations.map((o) => {
            const X = geom.atoms[o.atom].x;
            const Y = -geom.atoms[o.atom].y;
            return Math.max(Math.abs(fit.a * X + fit.tx - o.px), Math.abs(fit.c * Y + fit.ty - o.py));
        });
        const sorted = residuals.slice().sort((p, q) => p - q);
        const median = sorted[Math.floor(sorted.length / 2)];
        const keep = observations.filter((o, k) => residuals[k] <= Math.max(0.5, median * 3));
        if (keep.length < 4 || keep.length === observations.length) break;
        observations = keep;
        const refit = solve(observations);
        if (!refit) break;
        fit = refit;
    }

    if (!Number.isFinite(fit.a) || Math.abs(fit.a) < 1e-6) return null;
    return { s: fit.a, tx: fit.tx, ty: fit.ty, sy: fit.c };
}

/**
 * Sum of per-atom Gaussians, sampled on a pixel grid.
 *
 * The Gaussian is truncated at three sigma. Without that this is O(atoms ×
 * grid cells) for every cell, and a 40-atom molecule on a 74×60 grid is
 * 177,000 exponentials per tile — slow enough to feel when a page of sixteen
 * redraws.
 */
function buildField(geom, transform, attributions, width, height) {
    const positions = geom.atoms.map((a) => ({
        px: transform.s * a.x + transform.tx,
        py: transform.sy * -a.y + transform.ty,
    }));

    // Median bond length in pixels sets the blob size.
    const lengths = geom.bonds
        .map((b) => {
            const p = positions[b.a];
            const q = positions[b.b];
            if (!p || !q) return NaN;
            return Math.hypot(p.px - q.px, p.py - q.py);
        })
        .filter((v) => Number.isFinite(v) && v > 0)
        .sort((a, b) => a - b);
    if (!lengths.length) return null;
    const bondLength = lengths[Math.floor(lengths.length / 2)];
    const sigma = Math.max(3, bondLength * SIGMA_BONDS);
    const cutoff = sigma * 3;
    const twoSigmaSq = 2 * sigma * sigma;

    const cols = Math.max(2, Math.ceil(width / GRID_STEP));
    const rows = Math.max(2, Math.ceil(height / GRID_STEP));
    const values = new Float64Array(cols * rows);

    const n = Math.min(positions.length, attributions.length);
    for (let a = 0; a < n; a++) {
        const weight = attributions[a];
        if (!Number.isFinite(weight) || weight === 0) continue;
        const { px, py } = positions[a];

        const c0 = Math.max(0, Math.floor((px - cutoff) / GRID_STEP));
        const c1 = Math.min(cols - 1, Math.ceil((px + cutoff) / GRID_STEP));
        const r0 = Math.max(0, Math.floor((py - cutoff) / GRID_STEP));
        const r1 = Math.min(rows - 1, Math.ceil((py + cutoff) / GRID_STEP));

        for (let r = r0; r <= r1; r++) {
            const dy = r * GRID_STEP - py;
            const dy2 = dy * dy;
            for (let c = c0; c <= c1; c++) {
                const dx = c * GRID_STEP - px;
                const d2 = dx * dx + dy2;
                if (d2 > cutoff * cutoff) continue;
                values[r * cols + c] += weight * Math.exp(-d2 / twoSigmaSq);
            }
        }
    }

    return { values, cols, rows };
}

/**
 * Turn the field into contour bands and slide them in behind the molecule.
 *
 * The bands go immediately after the background rectangle so the molecule's
 * own bonds and labels stay on top and legible.
 */
function injectContours(svg, field, vmax, width, height) {
    const { values, cols, rows } = field;

    let peak = 0;
    for (const v of values) {
        const a = Math.abs(v);
        if (a > peak) peak = a;
    }
    if (!(peak > 0)) return svg;

    // Scale with the dataset, as the ball renderer does, so two molecules are
    // comparable; fall back to this molecule's own peak if that would make the
    // whole field invisible.
    const limit = vmax > 0 ? Math.min(peak, vmax) : peak;
    if (!(limit > 0)) return svg;

    // d3's marching squares returns the region where the field is *at or
    // above* a threshold. That is what we want for the positive side, and the
    // exact opposite of what we want for the negative side: asking for -0.4
    // would return everything except the negative blob, which is almost the
    // whole canvas. So the negative bands are generated from the negated
    // field with the same positive thresholds, which gives the region where
    // the original field is at or below -t.
    const step = limit / LEVELS;
    const thresholds = [];
    for (let k = 1; k <= LEVELS; k++) thresholds.push(k * step);

    const generator = d3.contours().size([cols, rows]).thresholds(thresholds);
    const positive = generator(Array.from(values));
    const negative = generator(Array.from(values, (v) => -v));

    const scaleX = width / ((cols - 1) || 1);
    const scaleY = height / ((rows - 1) || 1);
    const path = d3.geoPath();

    const parts = [`<g class="attr-contours" shape-rendering="geometricPrecision">`];
    const emit = (polygons, colour) => {
        for (const polygon of polygons) {
            const d = path(polygon);
            if (!d || d === "M0,0Z") continue;
            const t = Math.max(0, Math.min(1, polygon.value / limit));
            // Bands are translucent and nest, so the centre of a blob ends up
            // darkest without anything having to compute that explicitly.
            parts.push(
                `<path d="${d}" fill="${colour}" fill-opacity="${(0.07 + 0.13 * t).toFixed(3)}" ` +
                    `stroke="${colour}" stroke-opacity="${(0.2 + 0.45 * t).toFixed(3)}" ` +
                    `stroke-width="0.5" transform="scale(${scaleX},${scaleY})"/>`
            );
        }
    };
    emit(negative, NEG);
    emit(positive, POS);
    parts.push("</g>");
    const layer = parts.join("");

    return composeLayers(svg, layer);
}

/**
 * Rebuild the drawing as three explicit layers:
 *
 *   1. the opaque white background RDKit already draws
 *   2. the contour field
 *   3. the molecule — bonds and atom labels — on top
 *
 * Order alone is not quite enough. Over a saturated band the thin black bonds
 * and the coloured heteroatom labels lose contrast, so the molecule is drawn
 * twice: once as a slightly fattened white silhouette, then normally on top.
 * The halo is what keeps the structure readable no matter how dark the field
 * underneath gets.
 */
function composeLayers(svg, contourLayer) {
    const split = afterBackground(svg);
    if (split < 0) return svg;

    const closing = svg.lastIndexOf("</svg>");
    if (closing < 0 || closing <= split) return svg;

    const head = svg.slice(0, split);
    const molecule = svg.slice(split, closing);
    const tail = svg.slice(closing);

    // Strip per-element styling so the group's own white stroke and fill win;
    // otherwise each path's `stroke:#000000` would override them.
    const halo =
        `<g class="mol-halo" fill="#ffffff" stroke="#ffffff" stroke-width="3.6" ` +
        `stroke-linejoin="round" stroke-linecap="round" opacity="0.85">` +
        molecule.replace(/\s(?:style|fill|stroke|stroke-width)='[^']*'/g, "") +
        `</g>`;

    return head + contourLayer + halo + `<g class="mol-top">` + molecule + `</g>` + tail;
}

/**
 * Index just past RDKit's opaque background rectangle.
 *
 * Anything drawn before it is simply covered. RDKit writes it as
 * `<rect ...> </rect>` rather than self-closing, which an earlier version of
 * this missed — the contours were in the DOM, in the right place, and
 * invisible.
 */
function afterBackground(svg) {
    const rectStart = svg.indexOf("<rect");
    if (rectStart >= 0) {
        const paired = svg.indexOf("</rect>", rectStart);
        if (paired >= 0) return paired + "</rect>".length;
        const selfClose = svg.indexOf("/>", rectStart);
        if (selfClose >= 0) return selfClose + 2;
    }
    const open = svg.indexOf(">", svg.indexOf("<svg"));
    return open >= 0 ? open + 1 : -1;
}

