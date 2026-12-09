/*
 * A ~60 line test harness.
 *
 * There is no test runner in this project because there is no Node. Tests are
 * classic scripts that run in the browser against the same files the app
 * loads, which has the pleasant side effect that they exercise the real
 * execution environment rather than a simulated one.
 *
 * Results are rendered into the page and also left on `window.__testResults`
 * so they can be read programmatically.
 */
(function (scope) {
    "use strict";

    /** @type {{name: string, group: string, ok: boolean, error: string | null}[]} */
    const results = [];
    let currentGroup = "ungrouped";

    scope.group = function group(name) {
        currentGroup = name;
    };

    /**
     * Tests still in flight.
     *
     * A test may return a promise, and the parallel-training ones do. Without
     * tracking those, an async test that rejects would be recorded as a pass
     * — the throw happens long after `fn()` has returned. `settle()` is what
     * the runner waits on before reporting.
     * @type {Promise<any>[]}
     */
    const pending = [];

    scope.test = function test(name, fn) {
        const record = (err) =>
            results.push({
                name,
                group: currentGroup,
                ok: !err,
                error: err ? (err.message ? err.message : String(err)) : null,
            });

        let out;
        try {
            out = fn();
        } catch (err) {
            record(err);
            return;
        }
        if (out && typeof out.then === "function") {
            pending.push(out.then(() => record(null), record));
        } else {
            record(null);
        }
    };

    /** Resolves once every async test has finished. */
    scope.settle = function settle() {
        return Promise.all(pending);
    };

    scope.ok = function ok(value, message) {
        if (!value) throw new Error(message || `expected truthy, got ${JSON.stringify(value)}`);
    };

    scope.eq = function eq(actual, expected, message) {
        if (actual !== expected) {
            throw new Error(
                (message ? message + ": " : "") +
                    `expected ${JSON.stringify(expected)}, got ${JSON.stringify(actual)}`
            );
        }
    };

    scope.deepEq = function deepEq(actual, expected, message) {
        const a = JSON.stringify(actual);
        const b = JSON.stringify(expected);
        if (a !== b) {
            throw new Error((message ? message + ": " : "") + `expected ${b}, got ${a}`);
        }
    };

    scope.throws = function throws(fn, message) {
        let threw = false;
        try {
            fn();
        } catch (err) {
            threw = true;
        }
        if (!threw) throw new Error(message || "expected the function to throw");
    };

    scope.reportResults = function reportResults() {
        const passed = results.filter((r) => r.ok).length;
        const failed = results.length - passed;
        scope.__testResults = { total: results.length, passed, failed, results };

        const host = document.getElementById("results");
        if (!host) return scope.__testResults;

        const summary = document.createElement("p");
        summary.className = "summary " + (failed ? "fail" : "pass");
        summary.textContent = failed
            ? `${failed} of ${results.length} test(s) FAILED`
            : `all ${results.length} test(s) passed`;
        host.appendChild(summary);

        let lastGroup = null;
        for (const r of results) {
            if (r.group !== lastGroup) {
                lastGroup = r.group;
                const h = document.createElement("h2");
                h.textContent = r.group;
                host.appendChild(h);
            }
            const line = document.createElement("div");
            line.className = "case " + (r.ok ? "pass" : "fail");
            line.textContent = (r.ok ? "PASS  " : "FAIL  ") + r.name + (r.error ? " — " + r.error : "");
            host.appendChild(line);
        }
        return scope.__testResults;
    };
})(self);
