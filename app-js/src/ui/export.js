/**
 * Client-side result exports (CSV, JSON, and standalone SVG).
 *
 * Everything is built in memory and downloaded via a temporary Blob URL so
 * nothing ever leaves the browser.
 */

/**
 * Escape a single RFC-4180 CSV field.
 * @param {any} value
 * @returns {string}
 */
export function csvCell(value) {
    if (value === null || value === undefined) return "";
    if (typeof value === "number" && !Number.isFinite(value)) return "";
    const text = String(value);
    if (/[",\r\n]/.test(text)) return '"' + text.replace(/"/g, '""') + '"';
    return text;
}

/**
 * Serialise tabular data to RFC-4180 CSV.
 * @param {string[]} headers
 * @param {Array<Array<any>>} rows
 * @returns {string}
 */
export function toCsv(headers, rows) {
    const lines = [headers.map(csvCell).join(",")];
    for (const row of rows) {
        lines.push(row.map(csvCell).join(","));
    }
    return lines.join("\r\n") + "\r\n";
}

/**
 * Make a filename safe for download across OSes.
 * @param {string} name
 */
export function safeFilename(name) {
    return String(name || "export").replace(/[^a-zA-Z0-9._-]+/g, "_");
}

/**
 * Trigger a browser download for a text payload.
 * @param {string} filename
 * @param {string} text
 * @param {string} mime
 */
export function downloadText(filename, text, mime) {
    const blob = new Blob([text], { type: mime });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
}

/**
 * @param {string} filename
 * @param {string[]} headers
 * @param {Array<Array<any>>} rows
 */
export function downloadCsv(filename, headers, rows) {
    downloadText(filename, toCsv(headers, rows), "text/csv;charset=utf-8");
}

/**
 * @param {string} filename
 * @param {any} data
 */
export function downloadJson(filename, data) {
    downloadText(filename, JSON.stringify(data, null, 2) + "\n", "application/json;charset=utf-8");
}

/**
 * Download an SVG element or SVG markup string as a standalone .svg file.
 * @param {string} filename
 * @param {SVGElement | string | null} svg
 */
export function downloadSvg(filename, svg) {
    if (!svg) return;
    let markup = "";
    if (typeof svg === "string") {
        markup = svg.trim();
    } else {
        const clone = /** @type {SVGElement} */ (svg.cloneNode(true));
        if (!clone.getAttribute("xmlns")) {
            clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
        }
        markup = new XMLSerializer().serializeToString(clone);
    }
    if (!markup.includes("xmlns=")) {
        markup = markup.replace("<svg", '<svg xmlns="http://www.w3.org/2000/svg"');
    }
    if (!markup.startsWith("<?xml")) {
        markup = '<?xml version="1.0" encoding="UTF-8"?>\n' + markup;
    }
    downloadText(filename, markup, "image/svg+xml;charset=utf-8");
}

/**
 * Compact secondary button for panel export actions.
 * @param {string} label
 * @param {() => void} onClick
 */
export function exportButton(label, onClick) {
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = "export-button";
    btn.textContent = label;
    btn.addEventListener("click", onClick);
    return btn;
}

/**
 * A flex row holding one or more export buttons.
 * @param {HTMLElement[]} buttons
 */
export function exportBar(buttons) {
    const bar = document.createElement("div");
    bar.className = "export-bar";
    for (const b of buttons) bar.appendChild(b);
    return bar;
}
