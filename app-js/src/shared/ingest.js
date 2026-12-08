/*
 * Dataset ingest: delimiter sniffing, CSV/SDF parsing, column inference,
 * validation and seeded sampling.
 *
 * This is a *classic* script, like protocol.js, so that the compute worker can
 * load it with importScripts() and the browser test page can load it with a
 * <script> tag. It attaches itself to the shared `WISP` global.
 *
 * Nothing here touches RDKit directly: anything that needs to know whether a
 * string is a molecule takes an `isMolecule` callback. That keeps the whole
 * module testable without instantiating WebAssembly.
 *
 * Reference behaviour: GuessColumnsHandler / JobSubmissionHandler in
 * WISP/app/app.py. Deliberate divergences are commented where they occur.
 */
(function (scope) {
    "use strict";

    const WISP = (scope.WISP = scope.WISP || {});

    /** Python's cap in JobSubmissionHandler. */
    const MAX_ROWS = 5000;

    /** Candidate delimiters, in the order Python tried them. */
    const DELIMITERS = [",", "\t", ";"];

    // ------------------------------------------------------------- helpers

    /** Strip a UTF-8 BOM, which would otherwise corrupt the first header. */
    function stripBom(text) {
        return text.charCodeAt(0) === 0xfeff ? text.slice(1) : text;
    }

    /** Deterministic PRNG (mulberry32). */
    function mulberry32(seed) {
        let a = seed >>> 0;
        return function () {
            a = (a + 0x6d2b79f5) >>> 0;
            let t = Math.imul(a ^ (a >>> 15), 1 | a);
            t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
            return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
        };
    }

    /** FNV-1a, so a given file always samples the same way. */
    function hashString(str) {
        let h = 2166136261;
        for (let i = 0; i < str.length; i++) {
            h ^= str.charCodeAt(i);
            h = Math.imul(h, 16777619);
        }
        return h >>> 0;
    }

    function isBlank(value) {
        return value === undefined || value === null || String(value).trim() === "";
    }

    /** Finite-number test that rejects "" and whitespace, unlike Number(). */
    function isNumeric(value) {
        if (isBlank(value)) return false;
        return Number.isFinite(Number(String(value).trim()));
    }

    /**
     * Make header names unique and non-empty, so duplicated or blank columns
     * cannot silently overwrite each other.
     * @param {string[]} names
     */
    function uniqueColumns(names) {
        /** @type {Record<string, number>} */
        const seen = {};
        return names.map((raw, i) => {
            let name = String(raw == null ? "" : raw).trim();
            if (name === "") name = `column_${i + 1}`;
            if (seen[name] === undefined) {
                seen[name] = 1;
                return name;
            }
            seen[name] += 1;
            return `${name}_${seen[name]}`;
        });
    }

    // ------------------------------------------------------------- sniffing

    /** Mirrors `_is_sdf_file`: an SDF has a record terminator line. */
    function isSdf(text) {
        const lines = text.slice(0, 200000).split(/\r?\n/);
        for (const line of lines) {
            const t = line.trim();
            if (t === "$$$$" || t === "$$$") return true;
        }
        // A molblock counts line ("  6  5  0  0 ...") on line 4 is also a
        // strong signal for a single-record SDF with no terminator.
        return lines.length > 3 && /^\s*\d+\s+\d+\s+\d/.test(lines[3] || "");
    }

    /**
     * Choose a delimiter by parsing the first few lines with each candidate and
     * keeping the one that yields the most fields *consistently*.
     *
     * Python tried ",", then "\t", then ";" and accepted the first that did not
     * raise. pandas almost never raises, so a tab-separated file would come
     * back as a single column. Scoring is a deliberate improvement; ties fall
     * back to the Python order.
     *
     * @param {string} text
     * @param {{parseRows: (t: string) => string[][]} | null} [dsv] injected for tests
     */
    function sniffDelimiter(text, dsv) {
        const sample = text
            .split(/\r?\n/)
            .filter((l) => l.trim() !== "")
            .slice(0, 5)
            .join("\n");
        if (!sample) return ",";

        let best = ",";
        let bestScore = 0;
        for (const delim of DELIMITERS) {
            const rows = (dsv ? dsv.parseRows(sample) : scope.d3.dsvFormat(delim).parseRows(sample));
            const counts = rows.map((r) => r.length);
            if (!counts.length) continue;
            const consistent = counts.every((c) => c === counts[0]);
            const score = consistent && counts[0] > 1 ? counts[0] : 0;
            if (score > bestScore) {
                bestScore = score;
                best = delim;
            }
        }
        return best;
    }

    // -------------------------------------------------------------- parsing

    /**
     * Parse delimited text into row objects.
     * Rows that are entirely blank are dropped; short rows are padded.
     * @param {string} text
     * @returns {{rows: object[], columns: string[], format: string, delimiter: string}}
     */
    function parseDelimited(text) {
        const clean = stripBom(text);
        const delimiter = sniffDelimiter(clean);
        const raw = scope.d3.dsvFormat(delimiter).parseRows(clean);
        if (!raw.length) return { rows: [], columns: [], format: "csv", delimiter };

        const columns = uniqueColumns(raw[0]);
        /** @type {object[]} */
        const rows = [];
        for (let i = 1; i < raw.length; i++) {
            const cells = raw[i];
            if (!cells || cells.every((c) => isBlank(c))) continue;
            /** @type {Record<string, string>} */
            const row = {};
            for (let c = 0; c < columns.length; c++) {
                row[columns[c]] = cells[c] === undefined ? "" : cells[c];
            }
            rows.push(row);
        }

        const format =
            delimiter === "," ? "csv" : delimiter === "\t" ? "tsv" : "csv (semicolon)";
        return { rows, columns, format, delimiter };
    }

    /**
     * Parse an SDF. Each record yields its data fields plus `smiles` derived
     * from the molblock, and `_Name` when the title line is non-empty — close
     * to what PandasTools.LoadSDF produced for the Python app.
     *
     * @param {string} text
     * @param {(molblock: string) => string | null} molblockToSmiles
     */
    function parseSdf(text, molblockToSmiles) {
        const clean = stripBom(text);
        const records = clean.split(/^\s*\$\$\$\$\s*$/m);

        /** @type {object[]} */
        const rows = [];
        const columns = ["smiles"];
        const seenColumn = new Set(columns);
        let failed = 0;

        for (const record of records) {
            if (!record.trim()) continue;

            const lines = record.replace(/^\r?\n/, "").split(/\r?\n/);
            const endIdx = lines.findIndex((l) => l.trim() === "M  END");
            if (endIdx < 0) {
                failed++;
                continue;
            }

            const molblock = lines.slice(0, endIdx + 1).join("\n");
            const smiles = molblockToSmiles ? molblockToSmiles(molblock) : null;
            if (!smiles) {
                failed++;
                continue;
            }

            /** @type {Record<string, string>} */
            const row = { smiles };

            const title = (lines[0] || "").trim();
            if (title) {
                row._Name = title;
                if (!seenColumn.has("_Name")) {
                    seenColumn.add("_Name");
                    columns.push("_Name");
                }
            }

            // Data fields: "> <TAG>" then value lines until a blank line.
            for (let i = endIdx + 1; i < lines.length; i++) {
                const match = /^>\s*<([^>]*)>/.exec(lines[i]);
                if (!match) continue;
                const tag = match[1].trim();
                if (!tag) continue;

                /** @type {string[]} */
                const value = [];
                let j = i + 1;
                for (; j < lines.length; j++) {
                    if (lines[j].trim() === "") break;
                    value.push(lines[j]);
                }
                row[tag] = value.join("\n").trim();
                if (!seenColumn.has(tag)) {
                    seenColumn.add(tag);
                    columns.push(tag);
                }
                i = j;
            }

            rows.push(row);
        }

        return { rows, columns, format: "sdf", delimiter: null, failedRecords: failed };
    }

    /**
     * Parse either format.
     * @param {string} text
     * @param {{molblockToSmiles?: (m: string) => string | null}} [deps]
     */
    function parseDataset(text, deps) {
        const d = deps || {};
        return isSdf(text) ? parseSdf(text, d.molblockToSmiles) : parseDelimited(text);
    }

    // ------------------------------------------------------- column sniffing

    /** Up to `n` non-blank sample values from a column. */
    function sampleValues(rows, column, n) {
        const out = [];
        for (const row of rows) {
            const v = row[column];
            if (!isBlank(v)) {
                out.push(String(v).trim());
                if (out.length >= n) break;
            }
        }
        return out;
    }

    /**
     * Columns whose sampled values parse as molecules.
     * Python sampled 10 values and kept any column with at least one hit.
     * @param {object[]} rows
     * @param {string[]} columns
     * @param {(s: string) => boolean} isMolecule
     */
    function sniffSmilesColumns(rows, columns, isMolecule) {
        const hits = [];
        for (const col of columns) {
            const samples = sampleValues(rows, col, 10);
            if (!samples.length) continue;
            let score = 0;
            for (const s of samples) if (isMolecule(s)) score++;
            if (score > 0) hits.push({ col, ratio: score / samples.length });
        }
        // Strongest first, so the default pick is the most molecule-like column.
        hits.sort((a, b) => b.ratio - a.ratio);
        return hits.map((h) => h.col);
    }

    /** Columns whose sampled values look numeric, strongest first. */
    function sniffNumericColumns(rows, columns) {
        const hits = [];
        for (const col of columns) {
            const samples = sampleValues(rows, col, 10);
            if (!samples.length) continue;
            const score = samples.filter(isNumeric).length;
            if (score > 0) hits.push({ col, ratio: score / samples.length });
        }
        hits.sort((a, b) => b.ratio - a.ratio);
        return hits.map((h) => h.col);
    }

    /**
     * Pre-select the *last* column whose name contains "smi"; otherwise fall
     * back to the most molecule-like sniffed column.
     *
     * Note on provenance: this "last match wins" rule comes from the loop in
     * GuessColumnsHandler, but that guess never reached the Python UI — the two
     * lines in ui.js that would have applied it are commented out, so a Python
     * user actually got whatever the browser pre-selected, i.e. the first entry
     * of an alphabetically sorted candidate list. We apply a default on
     * purpose; it is a divergence, not a reproduction. See ROADMAP §Phase 1.
     */
    function defaultSmilesColumn(columns, smilesColumns) {
        let byName = null;
        for (const col of columns) if (col.toLowerCase().includes("smi")) byName = col;
        if (byName && (!smilesColumns.length || smilesColumns.includes(byName))) return byName;
        return smilesColumns[0] || byName || null;
    }

    /**
     * Pre-select the last numeric column, never the SMILES column.
     *
     * Same provenance caveat as defaultSmilesColumn: Python computed this and
     * then did not use it. Both this rule and Python's effective one
     * (alphabetically first) are arbitrary — neither can know which property
     * the user wants to model. The Dataset panel exists so the pick is visible
     * and cheap to correct.
     */
    function defaultTargetColumn(columns, numericColumns, smilesCol) {
        const usable = numericColumns.filter((c) => c !== smilesCol);
        if (!usable.length) return null;
        let last = null;
        for (const col of columns) if (usable.includes(col)) last = col;
        return last || usable[0];
    }

    /**
     * Regression vs classification, matching `detect_binary_classification`:
     * exactly two distinct values (blanks counted as one) means classification.
     * @param {Array<string | number>} values
     */
    function detectTaskType(values) {
        const distinct = new Set();
        for (const v of values) distinct.add(isBlank(v) ? "__nan__" : String(v).trim());
        return distinct.size === 2 ? "classification" : "regression";
    }

    /**
     * Seeded downsample to `max` rows, as the Python app did at 5000.
     * @param {object[]} rows
     * @param {number} max
     * @param {() => number} rng
     */
    function capRows(rows, max, rng) {
        if (rows.length <= max) return { rows, downsampled: false };
        const shuffled = rows.slice();
        for (let i = shuffled.length - 1; i > 0; i--) {
            const j = Math.floor(rng() * (i + 1));
            const tmp = shuffled[i];
            shuffled[i] = shuffled[j];
            shuffled[j] = tmp;
        }
        return { rows: shuffled.slice(0, max), downsampled: true };
    }

    /**
     * Validate a chosen (smiles, target) pair over the whole dataset.
     * @param {object[]} rows
     * @param {string} smilesCol
     * @param {string} targetCol
     * @param {(s: string) => boolean} isMolecule
     */
    function validateSelection(rows, smilesCol, targetCol, isMolecule) {
        let validSmiles = 0;
        let numericTarget = 0;
        let usable = 0;
        const targetValues = [];

        for (const row of rows) {
            const smiles = row[smilesCol];
            const target = row[targetCol];
            const smilesOk = !isBlank(smiles) && isMolecule(String(smiles).trim());
            const targetOk = isNumeric(target);
            if (smilesOk) validSmiles++;
            if (targetOk) {
                numericTarget++;
                targetValues.push(String(target).trim());
            }
            if (smilesOk && targetOk) usable++;
        }

        return {
            total: rows.length,
            validSmiles,
            numericTarget,
            usable,
            taskType: detectTaskType(targetValues),
            willDownsample: usable > MAX_ROWS,
            maxRows: MAX_ROWS,
        };
    }

    WISP.ingest = {
        MAX_ROWS,
        DELIMITERS,
        stripBom,
        mulberry32,
        hashString,
        isBlank,
        isNumeric,
        uniqueColumns,
        isSdf,
        sniffDelimiter,
        parseDelimited,
        parseSdf,
        parseDataset,
        sampleValues,
        sniffSmilesColumns,
        sniffNumericColumns,
        defaultSmilesColumn,
        defaultTargetColumn,
        detectTaskType,
        capRows,
        validateSelection,
    };
})(self);
