/* global group, test, ok, eq, WISP */
/* Tests for src/shared/protocol.js — mostly guarding the job id format. */
(function () {
    "use strict";

    group("protocol");

    test("request and response kinds are defined", () => {
        ok(WISP.REQ.PING);
        ok(WISP.REQ.GUESS_COLUMNS);
        ok(WISP.REQ.VALIDATE_SELECTION);
        ok(WISP.REQ.RUN_JOB);
        ok(WISP.RES.READY);
        ok(WISP.RES.PROGRESS);
        ok(WISP.RES.LOG);
        ok(WISP.RES.RESULT);
        ok(WISP.RES.ERROR);
    });

    test("the six pipeline stages match the Python LogStep names", () => {
        eq(WISP.STAGES.length, 6);
        eq(WISP.STAGES[0], "Standardization");
        eq(WISP.STAGES[2], "Calc Atom Attributions");
        eq(WISP.STAGES[4], "Creating MMPs");
    });

    test("attribution colours match WISP.py", () => {
        eq(WISP.ATTRIBUTIONS.ATOM.color, "#10384f");
        eq(WISP.ATTRIBUTIONS.SHAP.color, "#9C0D38");
        eq(WISP.ATTRIBUTIONS.RDKIT.color, "#758ECD");
    });

    test("makeJobId keeps the Python <timestamp>__<hex> format", () => {
        const id = WISP.makeJobId(new Date(2026, 0, 2, 3, 4, 5));
        const [stamp, hex] = id.split("__");
        eq(stamp, "2026_01_02_03_04_05");
        ok(/^[0-9a-f]{32}$/.test(hex), "32 hex characters, got: " + hex);
    });

    test("makeJobId is unique across calls", () => {
        const a = WISP.makeJobId();
        const b = WISP.makeJobId();
        ok(a !== b);
    });

    test("job ids sort chronologically as strings", () => {
        const early = WISP.makeJobId(new Date(2026, 0, 1, 0, 0, 0));
        const later = WISP.makeJobId(new Date(2026, 11, 31, 23, 59, 59));
        ok(early < later, "zero-padded timestamps sort lexicographically");
    });
})();
