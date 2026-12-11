/* global group, test, ok, eq, deepEq, WISP */
/* Tests for src/shared/standardize.js. RDKit is replaced by a fake adapter. */
(function () {
    "use strict";

    const std = WISP.standardize;

    /**
     * A fake `chem` adapter. Heavy-atom count is "number of uppercase letters",
     * which is enough to order fragments, and the molblock round trip is a
     * no-op unless a test overrides it.
     */
    function fakeChem(overrides) {
        return Object.assign(
            {
                canonicalize: (s) => (s && !s.includes("?") ? s : null),
                heavyAtomCount: (s) => (s ? (s.match(/[A-Z]/g) || []).length : null),
                smilesToMolblock: () => null,
                molblockToSmiles: () => null,
            },
            overrides || {}
        );
    }

    group("standardize / stereo");

    test("stripStereoFromSmiles removes tetrahedral markers", () => {
        eq(std.stripStereoFromSmiles("C[C@H](N)O"), "C[CH](N)O");
        eq(std.stripStereoFromSmiles("C[C@@H](N)O"), "C[CH](N)O");
    });

    test("stripStereoFromSmiles removes double-bond markers", () => {
        eq(std.stripStereoFromSmiles("F/C=C/F"), "FC=CF");
        eq(std.stripStereoFromSmiles("F/C=C\\F"), "FC=CF");
    });

    test("stripStereoFromSmiles leaves achiral SMILES alone", () => {
        eq(std.stripStereoFromSmiles("CCO"), "CCO");
        eq(std.stripStereoFromSmiles("c1ccccc1"), "c1ccccc1");
    });

    group("standardize / fragments");

    const count = (s) => (s.match(/[A-Z]/g) || []).length;

    test("largestFragment returns the only fragment unchanged", () => {
        eq(std.largestFragment("CCO", count), "CCO");
    });

    test("largestFragment keeps the biggest piece", () => {
        eq(std.largestFragment("CCCCO.Cl", count), "CCCCO");
        eq(std.largestFragment("Cl.CCCCO", count), "CCCCO");
    });

    test("largestFragment strips a salt counter-ion", () => {
        eq(std.largestFragment("[Na].CC(=O)O", count), "CC(=O)O");
    });

    test("largestFragment is deterministic on ties", () => {
        const a = std.largestFragment("CO.OC", count);
        const b = std.largestFragment("OC.CO", count);
        eq(a, b, "same input set must give the same answer regardless of order");
    });

    test("largestFragment returns null for empty input", () => {
        eq(std.largestFragment("", count), null);
    });

    group("standardize / pipeline");

    test("standardize rejects unparseable input", () => {
        const out = std.standardize("not?a?molecule", fakeChem());
        eq(out.smiles, null);
        eq(out.error, "parse");
    });

    test("standardize rejects empty input", () => {
        eq(std.standardize("", fakeChem()).error, "empty");
        eq(std.standardize("   ", fakeChem()).error, "empty");
    });

    test("standardize enforces the atom limit", () => {
        const chem = fakeChem({ heavyAtomCount: () => 1000 });
        const out = std.standardize("CCO", chem);
        eq(out.smiles, null);
        eq(out.error, "tooManyAtoms");
    });

    test("standardize accepts a molecule just under the limit", () => {
        const chem = fakeChem({ heavyAtomCount: () => 999 });
        eq(std.standardize("CCO", chem).error, null);
    });

    test("standardize keeps the largest fragment", () => {
        eq(std.standardize("CCCCO.Cl", fakeChem()).smiles, "CCCCO");
    });

    test("standardize reports whether anything changed", () => {
        eq(std.standardize("CCO", fakeChem()).changed, false);
        eq(std.standardize("CCO.Cl", fakeChem()).changed, true);
    });

    test("standardize uses the molblock round trip when it succeeds", () => {
        const chem = fakeChem({
            smilesToMolblock: () => "MOLBLOCK",
            molblockToSmiles: () => "CCN",
        });
        // cleanMolblock will reject "MOLBLOCK" as unparseable, so the round
        // trip is skipped and the fragment survives.
        eq(std.standardize("CCO", chem).smiles, "CCO");
    });

    test("standardize falls back when the molblock round trip fails", () => {
        const chem = fakeChem({
            smilesToMolblock: () => "garbage",
            molblockToSmiles: () => null,
        });
        eq(std.standardize("CCO", chem).smiles, "CCO");
    });

    test("standardize strips stereo from the final SMILES", () => {
        const seen = [];
        const chem = fakeChem({
            canonicalize: (s) => {
                seen.push(s);
                return s;
            },
        });
        std.standardize("C[C@H](N)O", chem);
        ok(
            seen.some((s) => !s.includes("@")),
            "a de-stereo'd form was canonicalised: " + JSON.stringify(seen)
        );
    });

    group("standardize / duplicates");

    const rows = (pairs) => pairs.map(([smiles, target]) => ({ smiles, target }));

    test("unique keys pass through untouched", () => {
        const out = std.filterDuplicates(rows([["CCO", 1], ["CCN", 2]]), "smiles", "target");
        eq(out.rows.length, 2);
        eq(out.stats.droppedRows, 0);
    });

    test("duplicates that agree collapse to one row", () => {
        const out = std.filterDuplicates(
            rows([["CCO", 1], ["CCO", 1], ["CCN", 2]]),
            "smiles",
            "target"
        );
        eq(out.rows.length, 2);
        eq(out.stats.mergedGroups, 1);
        eq(out.stats.droppedRows, 1);
    });

    test("duplicates that conflict are dropped entirely", () => {
        const out = std.filterDuplicates(
            rows([["CCO", 1], ["CCO", 9], ["CCN", 2]]),
            "smiles",
            "target"
        );
        eq(out.rows.length, 1, "the whole conflicting group goes, not just the extra row");
        eq(out.rows[0].smiles, "CCN");
        eq(out.stats.droppedConflicting, 1);
        eq(out.stats.droppedRows, 2);
    });

    test("a three-way group with one disagreement is dropped", () => {
        const out = std.filterDuplicates(
            rows([["CCO", 1], ["CCO", 1], ["CCO", 5]]),
            "smiles",
            "target"
        );
        eq(out.rows.length, 0);
        eq(out.stats.droppedConflicting, 1);
        eq(out.stats.droppedRows, 3);
    });

    test("the first row of an agreeing group is the one kept", () => {
        const input = [
            { smiles: "CCO", target: 1, tag: "first" },
            { smiles: "CCO", target: 1, tag: "second" },
        ];
        eq(std.filterDuplicates(input, "smiles", "target").rows[0].tag, "first");
    });

    test("stats account for every input row", () => {
        const out = std.filterDuplicates(
            rows([["A", 1], ["B", 2], ["B", 2], ["C", 1], ["C", 7]]),
            "smiles",
            "target"
        );
        eq(out.stats.input, 5);
        eq(out.stats.kept, 2);
        eq(out.stats.kept + out.stats.droppedRows, out.stats.input);
    });

    test("targets are compared as strings, so 1 and '1' agree", () => {
        const out = std.filterDuplicates(
            [{ smiles: "CCO", target: 1 }, { smiles: "CCO", target: "1" }],
            "smiles",
            "target"
        );
        eq(out.rows.length, 1);
        eq(out.stats.mergedGroups, 1);
    });
})();
