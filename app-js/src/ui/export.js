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
 * Trigger a browser download for a Blob payload.
 * @param {string} filename
 * @param {Blob} blob
 */
export function downloadBlob(filename, blob) {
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
 * Trigger a browser download for a text payload.
 * @param {string} filename
 * @param {string} text
 * @param {string} mime
 */
export function downloadText(filename, text, mime) {
    downloadBlob(filename, new Blob([text], { type: mime }));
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
 * Normalise an SVG element or markup string into standalone .svg XML text.
 * @param {SVGElement | string | null} svg
 * @returns {string}
 */
export function formatSvgMarkup(svg) {
    if (!svg) return "";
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
    return markup;
}

/**
 * Download an SVG element or SVG markup string as a standalone .svg file.
 * @param {string} filename
 * @param {SVGElement | string | null} svg
 */
export function downloadSvg(filename, svg) {
    const markup = formatSvgMarkup(svg);
    if (!markup) return;
    downloadText(filename, markup, "image/svg+xml;charset=utf-8");
}

const CRC32_TABLE = (() => {
    const table = new Uint32Array(256);
    for (let i = 0; i < 256; i++) {
        let c = i;
        for (let k = 0; k < 8; k++) {
            c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1;
        }
        table[i] = c >>> 0;
    }
    return table;
})();

/** @param {Uint8Array} bytes */
function crc32(bytes) {
    let c = 0xffffffff;
    for (let i = 0; i < bytes.length; i++) {
        c = CRC32_TABLE[(c ^ bytes[i]) & 0xff] ^ (c >>> 8);
    }
    return (c ^ 0xffffffff) >>> 0;
}

/**
 * Build a spec-compliant uncompressed (Store) ZIP archive in memory.
 * Zero external dependencies; opens natively on macOS, Windows, and Linux.
 *
 * @param {Array<{name: string, content: string | Uint8Array}>} files
 * @returns {Uint8Array}
 */
export function buildZip(files) {
    const encoder = new TextEncoder();
    const parts = [];
    const central = [];
    let offset = 0;

    for (const file of files) {
        const nameBytes = encoder.encode(file.name);
        const dataBytes =
            typeof file.content === "string" ? encoder.encode(file.content) : file.content;
        const crc = crc32(dataBytes);

        // Local file header (30 bytes + filename)
        const local = new Uint8Array(30 + nameBytes.length);
        const lv = new DataView(local.buffer);
        lv.setUint32(0, 0x04034b50, true); // signature
        lv.setUint16(4, 20, true); // version needed
        lv.setUint16(6, 0x0800, true); // UTF-8 filename flag
        lv.setUint16(8, 0, true); // compression: store
        lv.setUint16(10, 0, true); // mod time
        lv.setUint16(12, 0x5421, true); // mod date (2022-01-01)
        lv.setUint32(14, crc, true);
        lv.setUint32(18, dataBytes.length, true);
        lv.setUint32(22, dataBytes.length, true);
        lv.setUint16(26, nameBytes.length, true);
        lv.setUint16(28, 0, true); // extra length
        local.set(nameBytes, 30);

        parts.push(local, dataBytes);

        // Central directory entry (46 bytes + filename)
        const cd = new Uint8Array(46 + nameBytes.length);
        const cv = new DataView(cd.buffer);
        cv.setUint32(0, 0x02014b50, true); // signature
        cv.setUint16(4, 20, true); // version made by
        cv.setUint16(6, 20, true); // version needed
        cv.setUint16(8, 0x0800, true); // UTF-8 flag
        cv.setUint16(10, 0, true); // store
        cv.setUint16(12, 0, true); // mod time
        cv.setUint16(14, 0x5421, true); // mod date
        cv.setUint32(16, crc, true);
        cv.setUint32(20, dataBytes.length, true);
        cv.setUint32(24, dataBytes.length, true);
        cv.setUint16(28, nameBytes.length, true);
        cv.setUint16(30, 0, true); // extra
        cv.setUint16(32, 0, true); // comment
        cv.setUint16(34, 0, true); // disk
        cv.setUint16(36, 0, true); // internal attrs
        cv.setUint32(38, 0, true); // external attrs
        cv.setUint32(42, offset, true); // local header offset
        cd.set(nameBytes, 46);
        central.push(cd);

        offset += local.length + dataBytes.length;
    }

    const cdOffset = offset;
    let cdSize = 0;
    for (const c of central) cdSize += c.length;

    // End of central directory record (22 bytes)
    const eocd = new Uint8Array(22);
    const ev = new DataView(eocd.buffer);
    ev.setUint32(0, 0x06054b50, true);
    ev.setUint16(4, 0, true);
    ev.setUint16(6, 0, true);
    ev.setUint16(8, files.length, true);
    ev.setUint16(10, files.length, true);
    ev.setUint32(12, cdSize, true);
    ev.setUint32(16, cdOffset, true);
    ev.setUint16(20, 0, true);

    const out = new Uint8Array(offset + cdSize + eocd.length);
    let pos = 0;
    for (const p of parts) {
        out.set(p, pos);
        pos += p.length;
    }
    for (const c of central) {
        out.set(c, pos);
        pos += c.length;
    }
    out.set(eocd, pos);
    return out;
}

/**
 * Download an array of `{ name, content }` entries as a .zip archive.
 * @param {string} filename
 * @param {Array<{name: string, content: string | Uint8Array}>} files
 */
export function downloadZip(filename, files) {
    const bytes = buildZip(files);
    downloadBlob(filename, new Blob([bytes], { type: "application/zip" }));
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
