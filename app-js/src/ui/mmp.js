/**
 * MMP overview — ridgeline (joyplot) of the target difference per MMP rule.
 *
 * Ported from renderMMPOverview in WISP/app/ui.js, which was already D3 +
 * RDKit.js. Kept deliberately close to the original: Gaussian KDE with
 * bandwidth 0.25 over 100 ticks, rows sorted by group mean, alternating fills,
 * every pair also drawn as a jittered point with a molecule-pair tooltip.
 *
 * Note the sign convention inherited from the Python endpoint: targetDiff is
 * target_2 - target_1, which is the opposite of `delta_target` elsewhere in
 * WISP. Flagged in ROADMAP.md as something to unify.
 */

import { smilesToSvg } from "../chem/rdkit.js";
import { downloadCsv, downloadSvg, exportBar, exportButton } from "./export.js";
import * as hover from "./hovercard.js";

/* global d3 */

const ROW_HEIGHT = 30;

/**
 * Data-adaptive Gaussian KDE bandwidth (Silverman's rule of thumb).
 * A fixed bandwidth fails whenever a target is on a much larger or smaller
 * scale than log-solubility (e.g. reaction yields 0–100% or tiny ΔpKi).
 * @param {number[]} values
 * @param {number} span
 */
function silvermanBandwidth(values, span) {
    const finite = values.filter(Number.isFinite).sort((a, b) => a - b);
    const n = finite.length;
    if (n < 2) return Math.max(span * 0.04, 1e-4);
    const std = d3.deviation(finite) || 0;
    const q1 = d3.quantile(finite, 0.25) || 0;
    const q3 = d3.quantile(finite, 0.75) || 0;
    const iqr = q3 - q1;
    const sigma = iqr > 0 && std > 0 ? Math.min(std, iqr / 1.34) : std || iqr / 1.34;
    const bw = sigma > 0 ? 0.9 * sigma * Math.pow(n, -0.2) : span * 0.04;
    return Math.max(bw, span * 0.015, 1e-4);
}

/** Size of each half of a transformation drawn on the y axis. */
const FRAGMENT_W = 78;
const FRAGMENT_H = 26;

/**
 * Rendered fragments, by SMILES.
 *
 * A dataset's rules reuse the same handful of fragments over and over —
 * `[*:1]C` alone appears in most of them — so without this the same depiction
 * is parsed and drawn hundreds of times.
 * @type {Map<string, string|null>}
 */
const fragmentCache = new Map();

/**
 * Draw one side of a transformation.
 *
 * The attachment point arrives as `[*:1]`, a mapped wildcard. The map number
 * carries no information once the rule is split in two — both halves always
 * carry the same one — and RDKit renders it as a cluttered `*:1` label, so it
 * is dropped and the bare `*` left to mark where the fragment attaches.
 *
 * @param {string} smiles
 * @returns {string | null} inner SVG markup, or null if it will not parse
 */
function fragmentSvg(smiles) {
    if (fragmentCache.has(smiles)) return fragmentCache.get(smiles);

    const cleaned = smiles.replace(/\[\*:\d+\]/g, "*");
    let svg = smilesToSvg(cleaned, { width: FRAGMENT_W, height: FRAGMENT_H });
    if (svg) {
        // Strip the XML prolog so the markup can be nested inside our own SVG.
        svg = svg.replace(/<\?xml[^>]*\?>/g, "").replace(/<!DOCTYPE[^>]*>/g, "").trim();
    }
    fragmentCache.set(smiles, svg || null);
    return svg || null;
}

/**
 * The y-axis label for one rule: the transformation drawn as two molecules.
 *
 * Falls back to the SMARTS text when either half will not parse — better a
 * readable string than an empty row.
 *
 * @param {any} parent d3 selection of the chart svg
 * @param {string} rule e.g. "[*:1]C>>[*:1]O"
 * @param {number} right x of the axis, labels end here
 * @param {number} centre y of the row
 */
function ruleLabel(parent, rule, right, centre) {
    const halves = rule.split(">>");
    const left = halves.length === 2 ? fragmentSvg(halves[0]) : null;
    const after = halves.length === 2 ? fragmentSvg(halves[1]) : null;

    if (!left || !after) {
        parent
            .append("text")
            .attr("x", right - 10)
            .attr("y", centre)
            .attr("text-anchor", "end")
            .attr("class", "group-label")
            .text(rule);
        return;
    }

    const arrowW = 16;
    const total = FRAGMENT_W * 2 + arrowW;
    const x0 = right - 10 - total;
    const top = centre - FRAGMENT_H / 2;

    const g = parent.append("g").attr("class", "rule-label").attr("title", rule);
    g.append("g")
        .attr("transform", `translate(${x0},${top})`)
        .html(left);
    g.append("text")
        .attr("x", x0 + FRAGMENT_W + arrowW / 2)
        .attr("y", centre)
        .attr("text-anchor", "middle")
        .attr("dominant-baseline", "central")
        .attr("font-size", 13)
        .attr("fill", "#444")
        .text("\u2192");
    g.append("g")
        .attr("transform", `translate(${x0 + FRAGMENT_W + arrowW},${top})`)
        .html(after);
    // The SMARTS is still worth having, just not on screen by default.
    g.append("title").text(rule);
}

/** @param {Array<{rule: string, targetDiff: number, smiles1: string, smiles2: string}>} data */
export function renderMMPOverview(data) {
    const svg = d3.select("#mmp-overview");
    svg.selectAll("*").remove();

    const panel = document.getElementById("panel-mmp");
    if (panel) {
        const oldBar = panel.querySelector(".export-bar");
        if (oldBar) oldBar.remove();
    }

    if (!data || !data.length) {
        svg.attr("height", 60)
            .append("text")
            .attr("x", 20)
            .attr("y", 34)
            .attr("font-size", 13)
            .attr("fill", "#666")
            .text("No matched molecular pairs to show.");
        return;
    }

    const margin = { top: 24, right: 60, bottom: 50, left: FRAGMENT_W * 2 + 40 };

    let groups = Array.from(
        d3.group(data, (d) => d.rule),
        ([key, values]) => ({
            rule: key,
            values: values.map((d) => d.targetDiff),
            pairs: values,
        })
    );
    groups.sort((a, b) => d3.mean(a.values) - d3.mean(b.values));

    const height = groups.length * ROW_HEIGHT + margin.top + margin.bottom;
    const container = svg.node() && svg.node().parentElement;
    const available = container ? container.clientWidth : 0;
    const width = Math.max(540, Math.min(960, available > 0 ? available - 4 : 760));
    svg.attr("width", width).attr("height", height);

    const allDiffs = data.map((d) => d.targetDiff);
    const extent = d3.extent(allDiffs);
    const span = (extent[1] - extent[0]) || 1;
    const bandwidth = silvermanBandwidth(allDiffs, span);

    const x = d3
        .scaleLinear()
        .domain([extent[0] - span * 0.05, extent[1] + span * 0.05])
        .range([margin.left, width - margin.right]);

    const y = d3
        .scaleBand()
        .domain(groups.map((g) => g.rule))
        .range([margin.top, height - margin.bottom])
        .paddingInner(0.3);

    const kde = kernelDensityEstimator(kernelGaussian(bandwidth), x.ticks(100));
    const maxDensity = d3.max(groups, (g) => d3.max(kde(g.values), (d) => d[1])) || 1;
    const yScale = d3.scaleLinear().domain([0, maxDensity]).range([0, y.bandwidth()]);

    // X axis
    svg.append("g")
        .attr("transform", `translate(0,${height - margin.bottom})`)
        .call(d3.axisBottom(x).ticks(6))
        .append("text")
        .attr("x", (margin.left + width - margin.right) / 2)
        .attr("y", 34)
        .attr("fill", "black")
        .attr("text-anchor", "middle")
        .attr("font-size", 12)
        .text("Δ target (molecule 2 − molecule 1)");

    groups.forEach((g, i) => {
        const density = kde(g.values);
        const baseline = y(g.rule) + y.bandwidth() / 2;

        const area = d3
            .area()
            .x((d) => x(d[0]))
            .y0(baseline)
            .y1((d) => baseline - yScale(d[1]))
            .curve(d3.curveBasis);

        svg.append("path")
            .datum(density)
            .attr("class", "area")
            .attr("fill", i % 2 === 0 ? "#2452ba" : "#a2bff4")
            .attr("d", area);

        ruleLabel(svg, g.rule, margin.left, baseline);

        // Jitter only when a point would land on top of an existing one.
        const memoX = [];
        const memoY = [];
        const jitter = (value, memo, down, up) => {
            const nearest = memo.reduce((min, v) => Math.min(min, Math.abs(value - v)), Infinity);
            if (nearest < 5) {
                const amount = Math.random() * (up + down) - down;
                memo.push(value + amount);
                return value + amount;
            }
            memo.push(value);
            return value;
        };

        svg.selectAll(null)
            .data(g.pairs)
            .join("circle")
            .attr("cx", (d) => jitter(x(d.targetDiff), memoX, 10, 10))
            .attr("cy", () => jitter(baseline, memoY, 10, 0))
            .attr("r", 3)
            .attr("fill", "black")
            .attr("opacity", 0.6)
            .style("cursor", "pointer")
            .on("mouseover", function (event, d) {
                d3.select(this).transition().duration(150).attr("r", 6).attr("fill", "red");
                hover.show(
                    event,
                    hover.pairCard(d, [
                        ["transformation", d.rule || "—"],
                        ["Δ target", d.targetDiff.toFixed(3)],
                    ])
                );
            })
            .on("mousemove", (event) => hover.place(event))
            .on("mouseout", function () {
                d3.select(this).transition().duration(150).attr("r", 3).attr("fill", "black");
                hover.hide();
            });
    });

    if (panel) {
        panel.appendChild(
            exportBar([
                exportButton("Download CSV", () => {
                    downloadCsv(
                        "mmp_overview.csv",
                        ["rule", "target_diff", "smiles_1", "smiles_2"],
                        data.map((d) => [d.rule, d.targetDiff, d.smiles1, d.smiles2])
                    );
                }),
                exportButton("Download SVG", () => downloadSvg("mmp_overview.svg", svg.node())),
            ])
        );
    }
}

function kernelDensityEstimator(kernel, X) {
    return (V) => X.map((x) => [x, d3.mean(V, (v) => kernel(x - v))]);
}

function kernelGaussian(bandwidth) {
    return (v) => (1 / (Math.sqrt(2 * Math.PI) * bandwidth)) * Math.exp(-0.5 * (v / bandwidth) ** 2);
}
