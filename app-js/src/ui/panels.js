/**
 * Simple result panels: Models, Evaluation, Feature Importance, WISP.
 *
 * Every chart here is SVG drawn with D3 rather than a server-rendered PNG,
 * which is the point of the port — these become hoverable and selectable in
 * later phases.
 */

import { mockBanner } from "./shell.js";

/* global d3 */

/** @param {string} id */
function panel(id) {
    const node = document.getElementById(id);
    if (!node) throw new Error("missing panel " + id);
    node.textContent = "";
    return node;
}

/** @param {HTMLElement} host @param {string} text */
function title(host, text) {
    const p = document.createElement("p");
    p.className = "panel-title";
    p.textContent = text;
    host.appendChild(p);
    return p;
}

// ------------------------------------------------------------------ Models

/** @param {any} result */
export function renderModels(result) {
    const host = panel("panel-models");
    title(host, "Performance overview across models and features");

    const table = document.createElement("table");
    table.className = "perf";

    const head = document.createElement("tr");
    for (const col of ["Model_Type", "Feature", "r2", "MAE", "RMSE"]) {
        const th = document.createElement("th");
        th.textContent = col;
        head.appendChild(th);
    }
    table.appendChild(head);

    // Python sorted by MAE ascending and formatted to 2 decimals.
    const rows = result.gridSearch.slice().sort((a, b) => a.mae - b.mae);
    for (const row of rows) {
        const tr = document.createElement("tr");
        for (const value of [row.model, row.feature, row.r2.toFixed(2), row.mae.toFixed(2), row.rmse.toFixed(2)]) {
            const td = document.createElement("td");
            td.textContent = String(value);
            tr.appendChild(td);
        }
        table.appendChild(tr);
    }
    host.appendChild(table);
}

// -------------------------------------------------------------- Evaluation

/** @param {any} result */
export function renderEvaluation(result) {
    const host = panel("panel-evaluation");
    title(host, "Predictive performance on the test set");

    const ev = result.evaluation;
    if (!ev || !ev.points.length) {
        host.appendChild(document.createTextNode("No evaluation data."));
        return;
    }

    if (ev.classification) {
        renderConfusion(host, ev.classification);
        return;
    }

    const wrap = document.createElement("div");
    wrap.style.background = "#fff";
    wrap.style.borderRadius = "4px";
    wrap.style.padding = "8px";
    wrap.style.display = "inline-block";
    host.appendChild(wrap);

    scatter(wrap, ev.points.map((p) => [p.predicted, p.experimental]), {
        xLabel: "predicted",
        yLabel: "experimental",
        legend: `r² = ${ev.metrics.r2.toFixed(2)}`,
        color: "#A43341",
        unityLine: true,
    });

    const metrics = document.createElement("p");
    metrics.style.fontSize = "12px";
    metrics.style.marginTop = "8px";
    metrics.textContent =
        `r² ${ev.metrics.r2.toFixed(3)} · R2 ${ev.metrics.R2.toFixed(3)} · ` +
        `MAE ${ev.metrics.mae.toFixed(3)} · RMSE ${ev.metrics.rmse.toFixed(3)}`;
    host.appendChild(metrics);
}

/**
 * Confusion matrix plus the weighted scores, standing in for the
 * ConfusionMatrixDisplay the classification branch saves in Python.
 * @param {HTMLElement} host
 * @param {any} m
 */
function renderConfusion(host, m) {
    const table = document.createElement("table");
    table.className = "perf";

    const head = document.createElement("tr");
    head.appendChild(document.createElement("th"));
    for (const label of m.labels) {
        const th = document.createElement("th");
        th.textContent = "predicted " + label;
        head.appendChild(th);
    }
    table.appendChild(head);

    m.confusion.forEach((row, i) => {
        const tr = document.createElement("tr");
        const th = document.createElement("th");
        th.textContent = "actual " + m.labels[i];
        tr.appendChild(th);
        for (const value of row) {
            const td = document.createElement("td");
            td.textContent = String(value);
            tr.appendChild(td);
        }
        table.appendChild(tr);
    });
    host.appendChild(table);

    const scores = document.createElement("p");
    scores.style.fontSize = "12px";
    scores.style.marginTop = "10px";
    scores.textContent =
        `accuracy ${m.accuracy.toFixed(3)} · precision ${m.precision.toFixed(3)} · ` +
        `recall ${m.recall.toFixed(3)} · F1 ${m.f1.toFixed(3)}  (weighted)`;
    host.appendChild(scores);
}

/**
 * A square scatter plot with an r²-style legend — the D3 equivalent of
 * plotting_helper.plot_2D.
 *
 * @param {HTMLElement} host
 * @param {Array<[number, number]>} points
 * @param {{xLabel: string, yLabel: string, legend?: string, color?: string, unityLine?: boolean}} opts
 */
export function scatter(host, points, opts) {
    const size = 360;
    const margin = { top: 16, right: 16, bottom: 46, left: 56 };
    const w = size - margin.left - margin.right;
    const h = size - margin.top - margin.bottom;

    const svg = d3.select(host).append("svg").attr("width", size).attr("height", size);
    const g = svg.append("g").attr("transform", `translate(${margin.left},${margin.top})`);

    const xExtent = d3.extent(points, (d) => d[0]);
    const yExtent = d3.extent(points, (d) => d[1]);
    const pad = (e) => {
        const span = (e[1] - e[0]) || 1;
        return [e[0] - span * 0.05, e[1] + span * 0.05];
    };

    const x = d3.scaleLinear().domain(pad(xExtent)).range([0, w]);
    const y = d3.scaleLinear().domain(pad(yExtent)).range([h, 0]);

    g.append("g").attr("transform", `translate(0,${h})`).call(d3.axisBottom(x).ticks(5));
    g.append("g").call(d3.axisLeft(y).ticks(5));

    if (opts.unityLine) {
        const lo = Math.max(x.domain()[0], y.domain()[0]);
        const hi = Math.min(x.domain()[1], y.domain()[1]);
        g.append("line")
            .attr("x1", x(lo)).attr("y1", y(lo))
            .attr("x2", x(hi)).attr("y2", y(hi))
            .attr("stroke", "#999").attr("stroke-dasharray", "4 3");
    }

    g.selectAll("circle")
        .data(points)
        .join("circle")
        .attr("cx", (d) => x(d[0]))
        .attr("cy", (d) => y(d[1]))
        .attr("r", 3.5)
        .attr("fill", opts.color || "#2c63e7")
        .attr("opacity", 0.55);

    svg.append("text")
        .attr("x", margin.left + w / 2).attr("y", size - 10)
        .attr("text-anchor", "middle").attr("font-size", 13)
        .text(opts.xLabel);

    svg.append("text")
        .attr("transform", `translate(14,${margin.top + h / 2}) rotate(-90)`)
        .attr("text-anchor", "middle").attr("font-size", 13)
        .text(opts.yLabel);

    if (opts.legend) {
        g.append("text")
            .attr("x", 6).attr("y", 12)
            .attr("font-size", 13).attr("fill", "#222")
            .text(opts.legend);
    }
    return svg;
}

// ------------------------------------------------------ Feature importance

/** @param {any} result */
export function renderImportance(result) {
    const host = panel("panel-importance");
    title(host, "Permutation feature importance (top 10)");

    const data = (result.featureImportance || []).slice(0, 10);
    if (!data.length) {
        host.appendChild(document.createTextNode("No importance data."));
        return;
    }

    const wrap = document.createElement("div");
    wrap.style.background = "#fff";
    wrap.style.borderRadius = "4px";
    wrap.style.padding = "8px";
    host.appendChild(wrap);

    const width = 560;
    const rowH = 26;
    const margin = { top: 10, right: 20, bottom: 36, left: 150 };
    const h = data.length * rowH;

    const svg = d3
        .select(wrap)
        .append("svg")
        .attr("width", width)
        .attr("height", h + margin.top + margin.bottom);
    const g = svg.append("g").attr("transform", `translate(${margin.left},${margin.top})`);
    const w = width - margin.left - margin.right;

    const x = d3
        .scaleLinear()
        .domain([0, d3.max(data, (d) => d.mean + d.std) || 1])
        .range([0, w]);
    const y = d3.scaleBand().domain(data.map((d) => d.name)).range([0, h]).padding(0.25);

    g.append("g").attr("transform", `translate(0,${h})`).call(d3.axisBottom(x).ticks(5));
    g.append("g").call(d3.axisLeft(y));

    g.selectAll("rect")
        .data(data)
        .join("rect")
        .attr("x", 0)
        .attr("y", (d) => y(d.name))
        .attr("height", y.bandwidth())
        .attr("width", (d) => x(d.mean))
        .attr("fill", "#2452ba")
        .attr("opacity", 0.75);

    // Whiskers stand in for the seaborn violin of the Python version.
    g.selectAll("line.err")
        .data(data)
        .join("line")
        .attr("class", "err")
        .attr("x1", (d) => x(Math.max(0, d.mean - d.std)))
        .attr("x2", (d) => x(d.mean + d.std))
        .attr("y1", (d) => y(d.name) + y.bandwidth() / 2)
        .attr("y2", (d) => y(d.name) + y.bandwidth() / 2)
        .attr("stroke", "#10243f")
        .attr("stroke-width", 1.5);

    svg.append("text")
        .attr("x", margin.left + w / 2)
        .attr("y", h + margin.top + 30)
        .attr("text-anchor", "middle")
        .attr("font-size", 12)
        .text("permutation importance");
}

// -------------------------------------------------------------------- WISP

/** @param {any} result */
export function renderWisp(result) {
    const host = panel("panel-wisp");
    title(host, "WISP — can the model's explanations be trusted?");
    if (result.mock) {
        host.appendChild(
            mockBanner(
                "The pairs and the molecule counts are real; the r² and sign-accuracy numbers " +
                    "are placeholders until the Δ-attribution analytics land in phase 6."
            )
        );
    }

    const s = result.wispSummary;
    if (!s) {
        host.appendChild(document.createTextNode("No WISP summary."));
        return;
    }

    const grid = document.createElement("div");
    grid.style.display = "flex";
    grid.style.flexWrap = "wrap";
    grid.style.gap = "16px";
    host.appendChild(grid);

    grid.appendChild(
        statCard("How well can we explain predictions?", [
            ["r² Δpred vs Δattr (variable part, training)", s.r2.fragmentTraining.toFixed(2)],
            ["sign accuracy (variable, training)", s.accuracy.fragment.training.toFixed(2)],
            ["sign accuracy (variable, test)", s.accuracy.fragment.test.toFixed(2)],
        ])
    );
    grid.appendChild(
        statCard("How well can we explain reality?", [
            ["r² Δreference vs Δattr (whole, test)", s.r2.wholeTest.toFixed(2)],
            ["sign accuracy (whole, training)", s.accuracy.whole.training.toFixed(2)],
            ["sign accuracy (whole, test)", s.accuracy.whole.test.toFixed(2)],
        ])
    );
    grid.appendChild(
        statCard("Dataset", [
            ["task type", s.taskType],
            ["molecules", String(s.nMolecules)],
            ["matched pairs", String(s.nPairs)],
        ])
    );
}

/**
 * @param {string} heading
 * @param {Array<[string, string]>} rows
 */
function statCard(heading, rows) {
    const card = document.createElement("div");
    card.style.background = "#fff";
    card.style.borderRadius = "4px";
    card.style.padding = "12px 14px";
    card.style.minWidth = "260px";
    card.style.flex = "1 1 260px";

    const h = document.createElement("p");
    h.style.fontWeight = "700";
    h.style.marginBottom = "8px";
    h.style.fontSize = "13px";
    h.textContent = heading;
    card.appendChild(h);

    for (const [label, value] of rows) {
        const line = document.createElement("div");
        line.style.display = "flex";
        line.style.justifyContent = "space-between";
        line.style.gap = "12px";
        line.style.fontSize = "12px";
        line.style.padding = "3px 0";

        const l = document.createElement("span");
        l.style.opacity = "0.75";
        l.textContent = label;
        const v = document.createElement("span");
        v.style.fontWeight = "700";
        v.textContent = value;

        line.append(l, v);
        card.appendChild(line);
    }
    return card;
}
