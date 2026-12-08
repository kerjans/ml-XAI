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
 * WISP. Flagged in ROADMAP_JS_PORT.md as something to unify.
 */

import { smilesToSvg } from "../chem/rdkit.js";

/* global d3 */

const ROW_HEIGHT = 20;
const BANDWIDTH = 0.25;

/** @param {Array<{rule: string, targetDiff: number, smiles1: string, smiles2: string}>} data */
export function renderMMPOverview(data) {
    const svg = d3.select("#mmp-overview");
    svg.selectAll("*").remove();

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

    const margin = { top: 24, right: 60, bottom: 50, left: 200 };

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
    svg.attr("height", height);
    const width = +svg.attr("width");

    const allDiffs = data.map((d) => d.targetDiff);
    const extent = d3.extent(allDiffs);
    const span = (extent[1] - extent[0]) || 1;

    const x = d3
        .scaleLinear()
        .domain([extent[0] - span * 0.05, extent[1] + span * 0.05])
        .range([margin.left, width - margin.right]);

    const y = d3
        .scaleBand()
        .domain(groups.map((g) => g.rule))
        .range([margin.top, height - margin.bottom])
        .paddingInner(0.3);

    const kde = kernelDensityEstimator(kernelGaussian(BANDWIDTH), x.ticks(100));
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

    const tooltip = d3.select("#tooltip");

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

        svg.append("text")
            .attr("x", margin.left - 10)
            .attr("y", baseline)
            .attr("text-anchor", "end")
            .attr("class", "group-label")
            .text(g.rule);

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

                const left = smilesToSvg(d.smiles1, { width: 150, height: 150 }) || "";
                const right = smilesToSvg(d.smiles2, { width: 150, height: 150 }) || "";
                tooltip
                    .style("opacity", 1)
                    .html(
                        `<p style="margin:0">Δ target: ${d.targetDiff.toFixed(3)}</p>` +
                            `<div style="display:flex;align-items:center">${left}` +
                            `<span class="mmp-arrow">&rArr;</span>${right}</div>`
                    )
                    .style("left", `${event.pageX + 12}px`)
                    .style("top", `${event.pageY - 20}px`);
                tooltip.selectAll("svg").style("width", "150px").style("height", "150px");
            })
            .on("mouseout", function () {
                d3.select(this).transition().duration(150).attr("r", 3).attr("fill", "black");
                tooltip.style("opacity", 0);
            });
    });
}

function kernelDensityEstimator(kernel, X) {
    return (V) => X.map((x) => [x, d3.mean(V, (v) => kernel(x - v))]);
}

function kernelGaussian(bandwidth) {
    return (v) => (1 / (Math.sqrt(2 * Math.PI) * bandwidth)) * Math.exp(-0.5 * (v / bandwidth) ** 2);
}
