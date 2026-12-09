/*
 * Shared harness for the parity suites.
 *
 * Each suite checks one module against values produced by the real Python
 * implementation. They grew up one at a time, each with its own table and its
 * own shape of result, which made "is the port faithful?" a question you could
 * only answer by opening five pages and reading five different layouts.
 *
 * This gives them one contract:
 *
 *   - a tolerance per quantity, declared at the check rather than assumed,
 *     because "exact" means something different for a bit vector, a descriptor
 *     computed in a different order, and an r2 rounded by RDKit to six figures;
 *   - one rendered table, so the suites read alike;
 *   - one `window.__parity` result, so parity.html can run them all and
 *     aggregate without knowing anything about any of them.
 *
 * A suite still owns its own computation and may render whatever extra detail
 * it likes; the harness only owns the scoring and the reporting.
 */
(function (scope) {
    "use strict";

    /**
     * How close counts as equal, by kind of quantity. A suite names the kind
     * rather than inventing a number, so the same decision is not made five
     * times in five places.
     */
    const TOLERANCE = {
        /** Bit-for-bit. Integers, counts, booleans, strings, set membership. */
        exact: 0,
        /** Double arithmetic reordered by a different implementation. */
        float: 1e-9,
        /**
         * RDKit.js rounds get_descriptors() output to about six significant
         * figures, so a descriptor can be right and still differ here.
         */
        rounded: 1e-5,
        /** Values that pass through a 32-bit float somewhere. */
        single: 1e-6,
    };

    /**
     * @param {string} name       short id, used by the aggregate runner
     * @param {string} [headline] one line describing what the suite proves
     */
    function ParitySuite(name, headline) {
        this.name = name;
        this.headline = headline || "";
        /** @type {Array<any>} */
        this.checks = [];
        /** @type {Array<string>} */
        this.notes = [];
        this.startedAt = Date.now();
    }

    /**
     * Compare two numbers (or two of anything, when tol is 0).
     *
     * NaN equals NaN here. Python produces NaN for a genuinely undefined
     * quantity — an r2 over a zero-variance group, a descriptor of an empty
     * molecule — and a port that reproduces that is correct, not broken.
     *
     * @param {string} name
     * @param {any} actual
     * @param {any} expected
     * @param {number|string} [tol] a number, or a key of TOLERANCE
     */
    ParitySuite.prototype.check = function (name, actual, expected, tol) {
        const t = resolveTolerance(tol);
        let ok;
        let diff = 0;

        if (typeof actual === "number" && typeof expected === "number") {
            const bothNaN = Number.isNaN(actual) && Number.isNaN(expected);
            diff = bothNaN ? 0 : Math.abs(actual - expected);
            ok = bothNaN || diff <= t;
        } else {
            ok = actual === expected;
            diff = ok ? 0 : NaN;
        }

        this.checks.push({ name, actual, expected, diff, tol: t, ok, n: 1 });
        return ok;
    };

    /**
     * Compare two sequences element by element, reporting the single worst
     * deviation. This is the per-quantity view: one line per quantity rather
     * than one line per molecule, with the worst case carried up so a single
     * bad element cannot hide inside an average.
     *
     * @param {string} name
     * @param {ArrayLike<number>} actual
     * @param {ArrayLike<number>} expected
     * @param {number|string} [tol]
     */
    ParitySuite.prototype.checkSeries = function (name, actual, expected, tol) {
        const t = resolveTolerance(tol);

        if (actual.length !== expected.length) {
            this.checks.push({
                name,
                actual: `length ${actual.length}`,
                expected: `length ${expected.length}`,
                diff: NaN,
                tol: t,
                ok: false,
                n: Math.max(actual.length, expected.length),
            });
            return false;
        }

        let worst = 0;
        let worstAt = -1;
        let mismatches = 0;
        for (let i = 0; i < actual.length; i++) {
            const a = actual[i];
            const b = expected[i];
            if (Number.isNaN(a) && Number.isNaN(b)) continue;
            const d = Math.abs(a - b);
            if (!(d <= t)) mismatches++;
            if (!(d <= worst)) {
                worst = d;
                worstAt = i;
            }
        }

        const ok = mismatches === 0;
        this.checks.push({
            name,
            actual: ok ? "match" : `${mismatches} of ${actual.length} differ`,
            expected: "match",
            diff: worst,
            tol: t,
            ok,
            n: actual.length,
            worstAt,
        });
        return ok;
    };

    /**
     * How many of n items matched, against a required fraction. For the cases
     * where the port is knowingly not exact — the charge-derived descriptors —
     * and the honest claim is a rate, not equality.
     *
     * @param {string} name
     * @param {number} matched
     * @param {number} total
     * @param {number} required fraction in [0, 1]
     */
    ParitySuite.prototype.checkRate = function (name, matched, total, required) {
        const rate = total ? matched / total : NaN;
        const ok = total > 0 && rate >= required;
        this.checks.push({
            name,
            actual: `${matched}/${total} (${(rate * 100).toFixed(1)}%)`,
            expected: `>= ${(required * 100).toFixed(0)}%`,
            diff: ok ? 0 : required - rate,
            tol: 0,
            ok,
            n: total,
            rate,
        });
        return ok;
    };

    /** A line of context for the report; not scored. */
    ParitySuite.prototype.note = function (text) {
        this.notes.push(text);
    };

    /** @returns {{total: number, passed: number, failed: number}} */
    ParitySuite.prototype.tally = function () {
        const failed = this.checks.filter((c) => !c.ok).length;
        return { total: this.checks.length, passed: this.checks.length - failed, failed };
    };

    /**
     * Render the standard table into `host` and publish `window.__parity`.
     * The published shape is the contract parity.html consumes.
     *
     * @param {HTMLElement} host
     */
    ParitySuite.prototype.publish = function (host) {
        const t = this.tally();
        const elapsed = Date.now() - this.startedAt;

        const parts = [];
        parts.push(
            `<div class="summary ${t.failed ? "fail" : "pass"}">` +
                `${t.passed}/${t.total} checks match Python` +
                (this.headline ? ` — ${escapeHtml(this.headline)}` : "") +
                `</div>`
        );
        for (const n of this.notes) {
            parts.push(`<p class="note">${escapeHtml(n)}</p>`);
        }
        parts.push(
            "<table><tr><th>quantity</th><th>n</th><th>javascript</th>" +
                "<th>python</th><th>worst |Δ|</th><th>tolerance</th></tr>"
        );
        for (const c of this.checks) {
            parts.push(
                `<tr><td${c.ok ? "" : ' class="bad"'}>${escapeHtml(c.name)}</td>` +
                    `<td class="num">${c.n}</td>` +
                    `<td class="num">${escapeHtml(show(c.actual))}</td>` +
                    `<td class="num">${escapeHtml(show(c.expected))}</td>` +
                    `<td class="num">${Number.isFinite(c.diff) ? c.diff.toExponential(1) : "—"}</td>` +
                    `<td class="num">${c.tol === 0 ? "exact" : c.tol.toExponential(0)}</td></tr>`
            );
        }
        parts.push("</table>");
        host.innerHTML = parts.join("");

        scope.__parity = {
            name: this.name,
            headline: this.headline,
            total: t.total,
            passed: t.passed,
            failed: t.failed,
            elapsedMs: elapsed,
            notes: this.notes.slice(),
            failures: this.checks
                .filter((c) => !c.ok)
                .map((c) => `${c.name}: js=${show(c.actual)} py=${show(c.expected)}`),
            checks: this.checks.map((c) => ({
                name: c.name,
                n: c.n,
                diff: c.diff,
                tol: c.tol,
                ok: c.ok,
            })),
        };
        return scope.__parity;
    };

    /**
     * Report that the suite could not run at all. A suite that throws must
     * still say so in the agreed shape, or the aggregate runner would wait on
     * it until it timed out and call it "slow" rather than "broken".
     */
    ParitySuite.prototype.fail = function (host, err) {
        const message = err && err.message ? err.message : String(err);
        host.innerHTML = `<div class="summary fail">${escapeHtml(message)}</div>`;
        scope.__parity = {
            name: this.name,
            headline: this.headline,
            total: 0,
            passed: 0,
            failed: 1,
            error: message,
            failures: [message],
            checks: [],
        };
        return scope.__parity;
    };

    function resolveTolerance(tol) {
        if (tol === undefined) return TOLERANCE.float;
        if (typeof tol === "string") {
            if (!(tol in TOLERANCE)) throw new Error("Unknown tolerance: " + tol);
            return TOLERANCE[tol];
        }
        return tol;
    }

    function show(v) {
        if (typeof v === "number") {
            if (Number.isNaN(v)) return "NaN";
            if (Number.isInteger(v)) return String(v);
            return v.toPrecision(10);
        }
        return String(v);
    }

    function escapeHtml(s) {
        return String(s)
            .replace(/&/g, "&amp;")
            .replace(/</g, "&lt;")
            .replace(/>/g, "&gt;");
    }

    scope.ParitySuite = ParitySuite;
    scope.PARITY_TOLERANCE = TOLERANCE;
})(typeof self !== "undefined" ? self : globalThis);
