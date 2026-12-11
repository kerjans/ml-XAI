/**
 * Simple result panels: Models, Evaluation, Feature Importance, WISP.
 *
 * Every chart here is SVG drawn with D3 rather than a server-rendered PNG,
 * which is the point of the port — these become hoverable and selectable in
 * later phases.
 */

import { noteBanner } from "./shell.js";
import * as hover from "./hovercard.js";
import { downloadCsv, downloadJson, downloadSvg, exportBar, exportButton } from "./export.js";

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

const FEATURE_LABELS = {
    descriptors: "RDKit Molecular Descriptors",
};

/** @param {string} name */
function featureLabel(name) {
    return FEATURE_LABELS[name] || name;
}

/** @param {any} result */
export function renderModels(result) {
    const host = panel("panel-models");
    title(host, "Performance overview across models and features");

    const table = document.createElement("table");
    table.className = "perf";

    const isClassification = result.taskType === "classification";
    const columns = isClassification
        ? ["Model_Type", "Feature", "Accuracy", "Precision", "Recall", "F1"]
        : ["Model_Type", "Feature", "r2", "MAE", "RMSE"];

    const head = document.createElement("tr");
    for (const col of columns) {
        const th = document.createElement("th");
        th.textContent = col;
        head.appendChild(th);
    }
    table.appendChild(head);

    const fmt2 = (v) => (Number.isFinite(v) ? v.toFixed(2) : "n/a");

    // Classification sorts by F1 descending; regression by MAE ascending (as Python did).
    const rows = (result.gridSearch || []).slice().sort(
        isClassification
            ? (a, b) => (Number.isFinite(b.f1) ? b.f1 : -Infinity) - (Number.isFinite(a.f1) ? a.f1 : -Infinity)
            : (a, b) => (Number.isFinite(a.mae) ? a.mae : Infinity) - (Number.isFinite(b.mae) ? b.mae : Infinity)
    );
    for (const row of rows) {
        const tr = document.createElement("tr");
        const feature = featureLabel(row.feature);
        const cells = isClassification
            ? [
                  row.model,
                  feature,
                  fmt2(row.accuracy),
                  fmt2(row.precision),
                  fmt2(row.recall),
                  fmt2(row.f1),
              ]
            : [row.model, feature, fmt2(row.r2), fmt2(row.mae), fmt2(row.rmse)];
        for (const value of cells) {
            const td = document.createElement("td");
            td.textContent = String(value);
            tr.appendChild(td);
        }
        table.appendChild(tr);
    }
    host.appendChild(table);

    host.appendChild(
        exportBar([
            exportButton("Download CSV", () => {
                const headers =
                    result.taskType === "classification"
                        ? ["Model_Type", "Feature", "Accuracy", "Precision", "Recall", "F1"]
                        : ["Model_Type", "Feature", "r2", "R2", "MAE", "RMSE"];
                const dataRows = rows.map((row) => {
                    const feature = featureLabel(row.feature);
                    return result.taskType === "classification"
                        ? [row.model, feature, row.accuracy, row.precision, row.recall, row.f1]
                        : [row.model, feature, row.r2, row.R2, row.mae, row.rmse];
                });
                downloadCsv("grid_search.csv", headers, dataRows);
            }),
        ])
    );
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
        host.appendChild(
            exportBar([
                exportButton("Download Predictions CSV", () => {
                    downloadCsv(
                        "test_predictions.csv",
                        ["id", "smiles", "experimental", "predicted_prob"],
                        ev.points.map((p) => [p.id || "", p.smiles || "", p.experimental, p.predicted])
                    );
                }),
            ])
        );
        return;
    }

    const wrap = document.createElement("div");
    wrap.style.background = "#fff";
    wrap.style.borderRadius = "4px";
    wrap.style.padding = "8px";
    wrap.style.display = "inline-block";
    host.appendChild(wrap);

    const chartSvg = scatter(wrap, ev.points.map((p) => [p.predicted, p.experimental, p]), {
        xLabel: "predicted",
        yLabel: "experimental",
        legend: `r² = ${ev.metrics.r2.toFixed(2)}`,
        color: "#A43341",
        unityLine: true,
        hover: (d) => {
            const point = d[2] || {};
            if (!point.smiles) return null;
            return hover.moleculeCard(point, [
                ["predicted", d[0].toFixed(3)],
                ["experimental", d[1].toFixed(3)],
                ["error", (d[0] - d[1]).toFixed(3)],
            ]);
        },
    });

    const metrics = document.createElement("p");
    metrics.style.fontSize = "12px";
    metrics.style.marginTop = "8px";
    metrics.textContent =
        `r² ${ev.metrics.r2.toFixed(3)} · R2 ${ev.metrics.R2.toFixed(3)} · ` +
        `MAE ${ev.metrics.mae.toFixed(3)} · RMSE ${ev.metrics.rmse.toFixed(3)}`;
    host.appendChild(metrics);

    host.appendChild(
        exportBar([
            exportButton("Download Predictions CSV", () => {
                downloadCsv(
                    "test_predictions.csv",
                    ["id", "smiles", "experimental", "predicted", "error"],
                    ev.points.map((p) => [
                        p.id || "",
                        p.smiles || "",
                        p.experimental,
                        p.predicted,
                        p.predicted - p.experimental,
                    ])
                );
            }),
            exportButton("Download SVG", () => downloadSvg("evaluation_parity.svg", chartSvg.node())),
        ])
    );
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

    const dots = g
        .selectAll("circle")
        .data(points)
        .join("circle")
        .attr("cx", (d) => x(d[0]))
        .attr("cy", (d) => y(d[1]))
        .attr("r", 3.5)
        .attr("fill", opts.color || "#2c63e7")
        .attr("fill-opacity", 0.55);

    if (opts.hover) {
        hover.attach(
            dots.filter((d) => opts.hover(d) !== null),
            opts.hover,
            { radius: 3.5, hoverRadius: 7 }
        );
    }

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
    wrap.style.overflowX = "auto";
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

    const minVal = Math.min(0, d3.min(data, (d) => d.mean - d.std) || 0);
    const maxVal = Math.max(0, d3.max(data, (d) => d.mean + d.std) || 0) || 1;
    const x = d3.scaleLinear().domain([minVal, maxVal]).range([0, w]);
    const y = d3.scaleBand().domain(data.map((d) => d.name)).range([0, h]).padding(0.25);

    g.append("g").attr("transform", `translate(0,${h})`).call(d3.axisBottom(x).ticks(5));
    g.append("g").call(d3.axisLeft(y));

    if (minVal < 0) {
        g.append("line")
            .attr("x1", x(0))
            .attr("x2", x(0))
            .attr("y1", 0)
            .attr("y2", h)
            .attr("stroke", "#bbb")
            .attr("stroke-dasharray", "3 2");
    }

    const docs = (/** @type {any} */ (globalThis).WISP || {}).DESCRIPTOR_DOCS || {};
    /** A descriptor name says nothing on its own; the card says what it measures. */
    const describe = (d) => {
        const text = docs[d.name];
        return (
            `<p class="hc-title">${hover.escapeHtml(d.name)}</p>` +
            `<p class="hc-doc">${hover.escapeHtml(
                text || "No description available for this descriptor."
            )}</p>` +
            `<div class="hc-row"><span>permutation importance</span>` +
            `<b>${d.mean.toFixed(4)} ± ${d.std.toFixed(4)}</b></div>`
        );
    };

    // The whole row reacts, not just the bar: a short bar is a small target,
    // and the label is where the eye goes anyway.
    g.selectAll("rect.hit")
        .data(data)
        .join("rect")
        .attr("class", "hit")
        .attr("x", -margin.left)
        .attr("y", (d) => y(d.name))
        .attr("width", w + margin.left)
        .attr("height", y.bandwidth())
        .attr("fill", "transparent")
        .style("cursor", "help")
        .on("mouseover", (event, d) => hover.show(event, describe(d)))
        .on("mousemove", (event) => hover.place(event))
        .on("mouseout", () => hover.hide());

    g.selectAll("rect.bar")
        .data(data)
        .join("rect")
        .attr("class", "bar")
        .attr("x", (d) => x(Math.min(0, d.mean)))
        .attr("y", (d) => y(d.name))
        .attr("height", y.bandwidth())
        .attr("width", (d) => Math.abs(x(d.mean) - x(0)))
        .attr("fill", "#2452ba")
        .attr("opacity", 0.75)
        .style("pointer-events", "none");

    // Whiskers stand in for the seaborn violin of the Python version.
    g.selectAll("line.err")
        .data(data)
        .join("line")
        .attr("class", "err")
        .attr("x1", (d) => x(d.mean - d.std))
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

    host.appendChild(
        exportBar([
            exportButton("Download CSV", () => {
                downloadCsv(
                    "feature_importance.csv",
                    ["descriptor", "mean", "std"],
                    (result.featureImportance || []).map((d) => [d.name, d.mean, d.std])
                );
            }),
            exportButton("Download SVG", () => downloadSvg("feature_importance.svg", svg.node())),
        ])
    );
}

// -------------------------------------------------------------------- WISP

/** The colour Python uses for the "Atom Attributions" method throughout. */
const ATTR_COLOR = "#10384f";
/** WISP's positive-attribution red, reused for the held-out pairs. */
const TEST_COLOR = "#9C0D38";
/** Pairs that straddle the split: present, but not one of the two populations. */
const MIXED_COLOR = "#7a8899";

/**
 * Ask before attributing hundreds of molecules.
 *
 * This analysis needs an attribution for every molecule in a matched pair —
 * most of the dataset. That is the single most expensive thing the app does,
 * so it happens when the user asks for it rather than on the way to the
 * results, and what it will cost is stated before they commit.
 *
 * @param {HTMLElement} host
 * @param {any} inputs result.wispInputs
 */
function offerAnalysis(host, inputs) {
    const ids = new Set();
    for (const pair of inputs.pairs) {
        ids.add(pair.id1);
        ids.add(pair.id2);
    }
    const needed = Array.from(ids);
    const missing = needed.filter((id) => !wispService.peek(id)).length;

    const intro = document.createElement("p");
    intro.style.fontSize = "13px";
    intro.style.maxWidth = "70ch";
    intro.style.marginBottom = "12px";
    intro.textContent =
        `${inputs.pairs.length} matched pairs over ${needed.length} molecules. ` +
        (missing
            ? `${missing} of them still need attributing — the most expensive step in the app, ` +
              `so it runs only when you ask.`
            : "Every molecule it needs is already attributed, so this is instant.");
    host.appendChild(intro);

    const button = document.createElement("button");
    button.className = "nav-button";
    button.style.padding = "6px 14px";
    button.textContent = missing ? "Run the Δ-attribution analysis" : "Show the analysis";
    host.appendChild(button);

    const status = document.createElement("p");
    status.style.fontSize = "12px";
    status.style.marginTop = "10px";
    status.style.color = "#555";
    host.appendChild(status);

    button.addEventListener("click", async () => {
        const token = wispToken;
        const targetResult = wispResult;
        button.disabled = true;
        status.textContent = "attributing…";
        try {
            const started = Date.now();
            const values = await wispService.ensure(needed, (done, total) => {
                if (token !== wispToken) return;
                status.textContent = total ? `attributing ${done}/${total}…` : "attributing…";
            });
            if (token !== wispToken || targetResult !== wispResult) return;
            status.textContent = "running the analysis…";

            const WISP = /** @type {any} */ (globalThis).WISP;
            const analysis = WISP.wisp.analyse(inputs.pairs, {
                attributions: values,
                predictions: new Map(inputs.predictions),
                targets: new Map(inputs.targets),
                testIds: new Set(inputs.testIds),
            });

            if (token !== wispToken || targetResult !== wispResult) return;
            wispSummary = {
                taskType: targetResult.taskType,
                nMolecules: targetResult.nMolecules,
                nPairs: analysis.rows.length,
                nMixed: analysis.nMixed,
                nUnresolved: inputs.nUnresolved,
                elapsedMs: Date.now() - started,
                training: analysis.training,
                test: analysis.test,
                mixed: analysis.mixed,
                all: analysis.all,
                rows: analysis.rows,
            };
            renderWisp(targetResult);
        } catch (err) {
            if (token !== wispToken) return;
            button.disabled = false;
            status.textContent = "failed: " + (err && err.message ? err.message : err);
        }
    });
}

/** @param {number} v */
const fmt = (v) => (Number.isFinite(v) ? v.toFixed(2) : "n/a");
/** @param {number} v */
const pct = (v) => (Number.isFinite(v) ? (v * 100).toFixed(1) + "%" : "n/a");

/** @type {any} */
let wispService = null;
/** @type {any} */
let wispResult = null;
/** Cached per job, so switching tabs does not recompute. */
let wispSummary = null;
/** Guards against an in-flight Δ-analysis overwriting a newly selected job. */
let wispToken = 0;

/** Invalidate any in-flight Δ-analysis when clearing the results panels. */
export function clearWisp() {
    wispToken++;
    wispResult = null;
    wispSummary = null;
}

/**
 * @param {any} result
 * @param {any} [attributionService]
 */
export function renderWisp(result, attributionService) {
    if (result !== wispResult) {
        wispToken++;
        wispResult = result;
        wispSummary = null;
    }
    if (attributionService !== undefined) wispService = attributionService;

    const host = panel("panel-wisp");
    title(host, "WISP — can the model's explanations be trusted?");

    const inputs = result.wispInputs;
    if (!inputs || !inputs.pairs || !inputs.pairs.length) {
        host.appendChild(noteBanner("No matched molecular pairs were found in this dataset."));
        return;
    }
    if (!wispService || !wispService.available) {
        host.appendChild(
            noteBanner(
                "Atom attributions were skipped for this job, so there is nothing to compare."
            )
        );
        return;
    }

    if (!wispSummary) {
        offerAnalysis(host, inputs);
        return;
    }
    const s = wispSummary;

    const intro = document.createElement("p");
    intro.style.fontSize = "13px";
    intro.style.marginBottom = "14px";
    intro.style.maxWidth = "70ch";
    intro.textContent =
        "Each matched pair differs by a single fragment. If the per-atom attributions are " +
        "faithful, the change they imply should track the change the model actually predicts — " +
        "and the atoms the two molecules share should explain none of it.";
    host.appendChild(intro);

    host.appendChild(
        exportBar([
            exportButton("Download Pairs CSV", () => {
                downloadCsv(
                    "wisp_pairs.csv",
                    [
                        "id_1",
                        "id_2",
                        "smiles_1",
                        "smiles_2",
                        "transformation",
                        "split",
                        "delta_prediction",
                        "delta_target",
                        "delta_whole",
                        "delta_fragment",
                        "delta_constant",
                    ],
                    (s.rows || []).map((r) => [
                        r.id1,
                        r.id2,
                        r.smiles1,
                        r.smiles2,
                        r.transformation,
                        r.set,
                        r.deltaPrediction,
                        r.deltaTarget,
                        r.deltaWhole,
                        r.deltaFragment,
                        r.deltaConstant,
                    ])
                );
            }),
            exportButton("Download Summary JSON", () => {
                downloadJson("wisp_summary.json", {
                    taskType: s.taskType,
                    nMolecules: s.nMolecules,
                    nPairs: s.nPairs,
                    nMixed: s.nMixed,
                    nUnresolved: s.nUnresolved,
                    training: s.training,
                    test: s.test,
                    mixed: s.mixed,
                    all: s.all,
                });
            }),
        ])
    );

    const grid = document.createElement("div");
    grid.style.display = "flex";
    grid.style.flexWrap = "wrap";
    grid.style.gap = "16px";
    grid.style.marginBottom = "20px";
    host.appendChild(grid);

    grid.appendChild(
        statCard(`Training set — ${s.training.nPairs} pairs`, [
            ["r² Δpred vs Δattr (whole molecule)", fmt(s.training.r2.predictionWhole)],
            ["r² Δpred vs Δattr (variable part)", fmt(s.training.r2.predictionFragment)],
            ["sign accuracy (whole molecule)", pct(s.training.accuracy.whole)],
            ["sign accuracy (variable part)", pct(s.training.accuracy.fragment)],
            ["r² Δreference vs Δattr", fmt(s.training.r2.targetWhole)],
        ])
    );
    grid.appendChild(
        statCard(`Test set — ${s.test.nPairs} pairs`, [
            ["r² Δpred vs Δattr (whole molecule)", fmt(s.test.r2.predictionWhole)],
            ["r² Δpred vs Δattr (variable part)", fmt(s.test.r2.predictionFragment)],
            ["sign accuracy (whole molecule)", pct(s.test.accuracy.whole)],
            ["sign accuracy (variable part)", pct(s.test.accuracy.fragment)],
            ["r² Δreference vs Δattr", fmt(s.test.r2.targetWhole)],
        ])
    );
    grid.appendChild(
        statCard("Dataset", [
            ["task type", s.taskType],
            ["molecules", String(s.nMolecules)],
            ["matched pairs analysed", String(s.nPairs)],
            ["pairs across the split", String(s.nMixed)],
            ["constant term σ (all pairs)", fmt(s.all.constant.std)],
        ])
    );

    // --- scatter grid: one row per quantity, one column per split.
    //
    // These were a single plot per quantity with test pairs coloured red,
    // which was a poor way to show it: the test points were 38 of 944 and lost
    // in the cloud, and the 282 pairs that straddle the split were silently
    // drawn in the training colour while being excluded from every statistic.
    // Splitting them apart means each plot shows one population and its own r2.
    const rows = s.rows || [];
    const bySet = {
        training: rows.filter((r) => r.set === "training"),
        test: rows.filter((r) => r.set === "test"),
        mixed: rows.filter((r) => r.set === "mixed"),
    };

    const SPLITS = [
        { key: "training", label: "Training", color: ATTR_COLOR,
          hint: "both molecules used in training" },
        { key: "test", label: "Test", color: TEST_COLOR,
          hint: "both molecules held out" },
        { key: "mixed", label: "Train/test mixed", color: MIXED_COLOR,
          hint: "one molecule either side of the split" },
    ];

    const QUANTITIES = [
        { y: (r) => r.deltaWhole, x: (r) => r.deltaPrediction,
          xLabel: "ΔPredictions MMP", yLabel: "ΔAttributions (whole Mol)",
          r2: (m) => m.r2.predictionWhole },
        { y: (r) => r.deltaFragment, x: (r) => r.deltaPrediction,
          xLabel: "ΔPredictions MMP", yLabel: "ΔAttributions (Variable)",
          r2: (m) => m.r2.predictionFragment },
        { y: (r) => r.deltaWhole, x: (r) => r.deltaTarget,
          xLabel: "ΔReference MMP", yLabel: "ΔAttributions (whole Mol)",
          r2: (m) => m.r2.targetWhole },
    ];

    for (const q of QUANTITIES) {
        const heading = document.createElement("p");
        heading.style.fontWeight = "700";
        heading.style.fontSize = "13px";
        heading.style.margin = "18px 0 2px";
        heading.textContent = `${q.yLabel} vs ${q.xLabel}`;
        host.appendChild(heading);

        const row = document.createElement("div");
        row.style.display = "flex";
        row.style.flexWrap = "wrap";
        row.style.gap = "14px";
        host.appendChild(row);

        for (const split of SPLITS) {
            const group = bySet[split.key];
            const metrics = s[split.key];
            deltaScatter(row, {
                rows: group,
                x: q.x,
                y: q.y,
                xLabel: q.xLabel,
                yLabel: `${split.label} — ${group.length} pairs`,
                // The card names the quantity; the heading names the split.
                valueLabel: q.yLabel,
                color: split.color,
                caption: metrics
                    ? `r² = ${fmt(q.r2(metrics))} · ${split.hint}`
                    : split.hint,
            });
        }
    }

    // constantHistogram titles its own card, so no section heading here.
    const histRow = document.createElement("div");
    histRow.style.display = "flex";
    histRow.style.flexWrap = "wrap";
    histRow.style.gap = "14px";
    histRow.style.marginTop = "18px";
    host.appendChild(histRow);
    constantHistogram(histRow, s.all.constant);
}

/**
 * Δprediction against Δattribution, one dot per pair.
 * Port of plot_MMP_correlations' scatter panels (no unity line, as Python
 * passes include_line=False there).
 */
function deltaScatter(host, opts) {
    const points = opts.rows
        .map((r) => ({ x: opts.x(r), y: opts.y(r), row: r }))
        .filter((p) => Number.isFinite(p.x) && Number.isFinite(p.y));

    const box = chartBox(host, opts.yLabel, opts.caption);
    if (!points.length) {
        box.appendChild(document.createTextNode("No pairs to plot."));
        return;
    }

    // Sized so the three splits sit side by side rather than wrapping.
    const margin = { top: 8, right: 8, bottom: 40, left: 56 };
    const w = 210;
    const h = 180;

    const svg = d3
        .select(box)
        .append("svg")
        .attr("width", w + margin.left + margin.right)
        .attr("height", h + margin.top + margin.bottom);

    const x = d3.scaleLinear().domain(pad(d3.extent(points, (p) => p.x))).range([0, w]);
    const y = d3.scaleLinear().domain(pad(d3.extent(points, (p) => p.y))).range([h, 0]);

    const g = svg.append("g").attr("transform", `translate(${margin.left},${margin.top})`);

    // Zero lines: the sign agreement the accuracy figure measures is exactly
    // whether a dot sits in the same half as its partner axis.
    for (const [x1, y1, x2, y2] of [
        [x(0), 0, x(0), h],
        [0, y(0), w, y(0)],
    ]) {
        if (!Number.isFinite(x1) || !Number.isFinite(y1)) continue;
        g.append("line")
            .attr("x1", x1)
            .attr("y1", y1)
            .attr("x2", x2)
            .attr("y2", y2)
            .attr("stroke", "#d7dde3")
            .attr("stroke-width", 1);
    }

    g.append("g").attr("transform", `translate(0,${h})`).call(d3.axisBottom(x).ticks(5));
    g.append("g").call(d3.axisLeft(y).ticks(5));

    const dots = g
        .selectAll("circle")
        .data(points)
        .join("circle")
        .attr("cx", (p) => x(p.x))
        .attr("cy", (p) => y(p.y))
        .attr("r", 2.5)
        .attr("fill", opts.color || ATTR_COLOR)
        .attr("fill-opacity", 0.45);

    hover.attach(
        dots,
        (p) =>
            hover.pairCard(p.row, [
                ["transformation", p.row.transformation || "—"],
                [opts.xLabel, p.x.toFixed(3)],
                [opts.valueLabel || opts.yLabel, p.y.toFixed(3)],
            ]),
        { radius: 2.5, hoverRadius: 6 }
    );

    svg.append("text")
        .attr("x", margin.left + w / 2)
        .attr("y", h + margin.top + 36)
        .attr("text-anchor", "middle")
        .attr("font-size", 12)
        .text(opts.xLabel);

    if (opts.valueLabel) {
        svg.append("text")
            .attr("transform", `translate(13,${margin.top + h / 2}) rotate(-90)`)
            .attr("text-anchor", "middle")
            .attr("font-size", 11)
            .text(opts.valueLabel);
    }
}

/**
 * The spread of the constant term — the honesty check.
 * Port of plot_const_histogram / plot_histogram_one_dataset.
 */
function constantHistogram(host, constant) {
    const caption = `σ = ${fmt(constant.std)} — the shared atoms should explain nothing`;
    const box = chartBox(host, "ΔAttributions MMP (Constant)", caption);

    const counts = constant.histogram.counts || [];
    const edges = constant.histogram.binEdges || [];
    if (!counts.length) {
        box.appendChild(document.createTextNode("No pairs to plot."));
        return;
    }

    const margin = { top: 8, right: 10, bottom: 44, left: 56 };
    const w = 300;
    const h = 240;

    const svg = d3
        .select(box)
        .append("svg")
        .attr("width", w + margin.left + margin.right)
        .attr("height", h + margin.top + margin.bottom);

    const x = d3.scaleLinear().domain([edges[0], edges[edges.length - 1]]).range([0, w]);
    const y = d3
        .scaleLinear()
        .domain([0, d3.max(counts) || 1])
        .range([h, 0]);

    const g = svg.append("g").attr("transform", `translate(${margin.left},${margin.top})`);

    g.selectAll("rect")
        .data(counts)
        .join("rect")
        .attr("x", (d, i) => x(edges[i]))
        .attr("y", (d) => y(d))
        .attr("width", (d, i) => Math.max(1, x(edges[i + 1]) - x(edges[i]) - 1))
        .attr("height", (d) => h - y(d))
        .attr("fill", ATTR_COLOR)
        .attr("fill-opacity", 0.5)
        .attr("stroke", ATTR_COLOR);

    g.append("line")
        .attr("x1", x(0))
        .attr("y1", 0)
        .attr("x2", x(0))
        .attr("y2", h)
        .attr("stroke", "#9C0D38")
        .attr("stroke-dasharray", "3 3");

    g.append("g").attr("transform", `translate(0,${h})`).call(d3.axisBottom(x).ticks(5));
    g.append("g").call(d3.axisLeft(y).ticks(5));

    svg.append("text")
        .attr("x", margin.left + w / 2)
        .attr("y", h + margin.top + 36)
        .attr("text-anchor", "middle")
        .attr("font-size", 12)
        .text("ΔAttributions MMP (Constant)");

    svg.append("text")
        .attr("transform", `translate(14,${margin.top + h / 2}) rotate(-90)`)
        .attr("text-anchor", "middle")
        .attr("font-size", 12)
        .text("Count (pairs)");
}

/** A titled white card to draw one chart into. */
function chartBox(host, heading, caption) {
    const box = document.createElement("div");
    box.style.background = "#fff";
    box.style.borderRadius = "4px";
    box.style.padding = "10px 10px";

    const h = document.createElement("p");
    h.style.fontWeight = "700";
    h.style.fontSize = "12px";
    h.textContent = heading;
    box.appendChild(h);

    const c = document.createElement("p");
    c.style.fontSize = "12px";
    c.style.color = "#555";
    c.style.marginBottom = "6px";
    c.textContent = caption;
    box.appendChild(c);

    host.appendChild(box);
    return box;
}

/** Widen a d3 extent by 5% so points do not sit on the axis. */
function pad(extent) {
    const [lo, hi] = extent;
    if (!Number.isFinite(lo) || !Number.isFinite(hi)) return [0, 1];
    if (lo === hi) return [lo - 0.5, hi + 0.5];
    const margin = (hi - lo) * 0.05;
    return [lo - margin, hi + margin];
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
