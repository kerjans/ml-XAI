/* global group, test, ok, eq, deepEq, WISP */
/*
 * Unit tests for src/shared/mmpdb.js.
 *
 * These cover the parts that need no chemistry: graph splitting, attachment
 * labelling, the index filters, pairing and row order. Whether the chemistry
 * is right is settled separately by tests/mmp-parity.html, which compares
 * against the real mmpdb CLI.
 */
(function () {
    "use strict";

    const mmp = WISP.mmpdb;

    /** Build a parsed-molblock-shaped object directly; no V2000 text needed. */
    function graph(nAtoms, bondPairs) {
        return {
            header: ["", "", ""],
            countsLine: "",
            atoms: Array.from({ length: nAtoms }, () => ({
                x: "    0.0000", y: "    0.0000", z: "    0.0000",
                symbol: "C", massDiff: 0, chargeCode: 0, rest: "",
            })),
            bonds: bondPairs.map(([a, b]) => ({ a: a + 1, b: b + 1, order: 1, stereo: 0, rest: "" })),
            props: [],
            valid: true,
        };
    }

    group("mmpdb / options");

    test("the default cut SMARTS matches mmpdb 2.1", () => {
        eq(
            mmp.CUT_SMARTS_ALIASES.default,
            "[#6+0;!$(*=,#[!#6])]!@!=!#[!#0;!#1;!$([CH2]);!$([CH3][CH2])]"
        );
    });

    test("fragment defaults match DEFAULT_FRAGMENT_OPTIONS", () => {
        eq(mmp.FRAGMENT_DEFAULTS.maxHeavies, 100);
        eq(mmp.FRAGMENT_DEFAULTS.maxRotatableBonds, 10);
        eq(mmp.FRAGMENT_DEFAULTS.numCuts, 1);
        eq(mmp.HYDROGEN_CUT_SMILES, "[*][H]");
    });

    group("mmpdb / graph splitting");

    test("components finds one component for a connected chain", () => {
        const g = graph(4, [[0, 1], [1, 2], [2, 3]]);
        deepEq(mmp.components(g, null), [[0, 1, 2, 3]]);
    });

    test("components splits a chain when a bond is skipped", () => {
        const g = graph(4, [[0, 1], [1, 2], [2, 3]]);
        deepEq(mmp.components(g, { a: 1, b: 2 }), [[0, 1], [2, 3]]);
    });

    test("skipping a ring bond leaves the graph connected", () => {
        const ring = graph(4, [[0, 1], [1, 2], [2, 3], [3, 0]]);
        eq(mmp.components(ring, { a: 0, b: 1 }).length, 1, "a ring bond is not a cut");
    });

    test("components handles an already disconnected graph", () => {
        const g = graph(4, [[0, 1], [2, 3]]);
        eq(mmp.components(g, null).length, 2);
    });

    test("components handles a lone atom", () => {
        deepEq(mmp.components(graph(1, []), null), [[0]]);
    });

    group("mmpdb / attachment labelling");

    test("labelAttachment rewrites a bare dummy", () => {
        eq(mmp.labelAttachment("*CC"), "[*:1]CC");
        eq(mmp.labelAttachment("*c1ccccc1"), "[*:1]c1ccccc1");
    });

    test("labelAttachment rewrites a bracketed dummy", () => {
        eq(mmp.labelAttachment("[*][H]"), "[*:1][H]");
    });

    test("labelAttachment only rewrites the first dummy", () => {
        eq(mmp.labelAttachment("*CC").indexOf("[*:1]"), 0);
    });

    test("asMatches tolerates the empty object RDKit.js returns", () => {
        deepEq(mmp.asMatches({}), [], "no matches comes back as {} not []");
        deepEq(mmp.asMatches(null), []);
        deepEq(mmp.asMatches([{ atoms: [1, 2] }]), [{ atoms: [1, 2] }]);
    });

    group("mmpdb / index filters");

    const frag = (variableHeavies) => ({ variableHeavies });

    test("maxVariableRatio keeps small variable parts", () => {
        const opts = { maxVariableRatio: 0.2, minVariableRatio: null, maxVariableHeavies: null, minVariableHeavies: null };
        ok(mmp.allowFragment(frag(1), 10, opts), "1/10 is allowed");
        ok(mmp.allowFragment(frag(2), 10, opts), "2/10 is exactly at the limit");
        ok(!mmp.allowFragment(frag(3), 10, opts), "3/10 is over");
    });

    test("a hydrogen variable always passes the ratio filter", () => {
        const opts = { maxVariableRatio: 0.2, minVariableRatio: null, maxVariableHeavies: null, minVariableHeavies: null };
        ok(mmp.allowFragment(frag(0), 10, opts));
    });

    test("no filters means everything passes", () => {
        ok(mmp.allowFragment(frag(99), 10, mmp.INDEX_DEFAULTS));
    });

    group("mmpdb / indexing");

    /** Two compounds sharing a constant, differing by one substituent. */
    const fragmented = [
        {
            id: "a", smiles: "Cc1ccccc1", numHeavies: 7,
            fragmentations: [
                { variableSmiles: "*C", variableHeavies: 1, constantSmiles: "*c1ccccc1", constantHeavies: 6, constantWithH: "c1ccccc1" },
            ],
        },
        {
            id: "b", smiles: "Clc1ccccc1", numHeavies: 7,
            fragmentations: [
                { variableSmiles: "*Cl", variableHeavies: 1, constantSmiles: "*c1ccccc1", constantHeavies: 6, constantWithH: "c1ccccc1" },
            ],
        },
    ];

    test("two compounds sharing a constant make one pair", () => {
        const pairs = mmp.indexFragmentations(fragmented, { maxVariableRatio: 0.2 });
        eq(pairs.length, 1);
        eq(pairs[0].transformation, "[*:1]C>>[*:1]Cl");
        eq(pairs[0].constant, "[*:1]c1ccccc1");
    });

    test("pairs are ordered by the variable part", () => {
        const pairs = mmp.indexFragmentations(fragmented, { maxVariableRatio: 0.2 });
        eq(pairs[0].id1, "a", "'*C' sorts before '*Cl'");
        eq(pairs[0].id2, "b");
    });

    test("a lone compound makes no pair", () => {
        eq(mmp.indexFragmentations([fragmented[0]], {}).length, 0);
    });

    test("identical variables make no pair", () => {
        const same = [
            fragmented[0],
            { id: "c", smiles: "Cc1ccccc1", numHeavies: 7, fragmentations: fragmented[0].fragmentations },
        ];
        eq(mmp.indexFragmentations(same, {}).length, 0, "C>>C is not a transformation");
    });

    test("a compound matching a constant's with-H form becomes a hydrogen pair", () => {
        const withBenzene = fragmented.concat([
            { id: "h", smiles: "c1ccccc1", numHeavies: 6, fragmentations: [] },
        ]);
        const pairs = mmp.indexFragmentations(withBenzene, { maxVariableRatio: 0.2 });
        const hydrogen = pairs.filter((p) => p.transformation.indexOf("[H]") >= 0);
        eq(hydrogen.length, 2, "both C and Cl pair against H");
        ok(hydrogen.every((p) => p.id2 === "h"), "'[*][H]' sorts last");
    });

    test("the ratio filter removes oversized variable parts", () => {
        const big = [
            { id: "a", smiles: "CCCC", numHeavies: 4, fragmentations: [{ variableSmiles: "*CC", variableHeavies: 2, constantSmiles: "*CC", constantHeavies: 2, constantWithH: "CC" }] },
            { id: "b", smiles: "CCCN", numHeavies: 4, fragmentations: [{ variableSmiles: "*CN", variableHeavies: 2, constantSmiles: "*CC", constantHeavies: 2, constantWithH: "CC" }] },
        ];
        eq(mmp.indexFragmentations(big, {}).length, 1, "allowed with no filter");
        eq(mmp.indexFragmentations(big, { maxVariableRatio: 0.2 }).length, 0, "2/4 exceeds 0.2");
    });

    group("mmpdb / largest constant");

    test("keepLargestConstant keeps one row per compound pair", () => {
        const chem = { heavyAtomCount: (s) => (s.match(/[A-Za-z]/g) || []).length };
        const pairs = [
            { id1: "a", id2: "b", constant: "[*:1]C", transformation: "x>>y" },
            { id1: "a", id2: "b", constant: "[*:1]CCCC", transformation: "p>>q" },
            { id1: "a", id2: "c", constant: "[*:1]CC", transformation: "r>>s" },
        ];
        const kept = mmp.keepLargestConstant(pairs, chem);
        eq(kept.length, 2);
        const ab = kept.find((p) => p.id2 === "b");
        eq(ab.constant, "[*:1]CCCC", "the largest constant wins, i.e. the smallest transformation");
    });

    test("constantAtomCount ignores the attachment point", () => {
        const chem = { heavyAtomCount: (s) => (s.match(/[A-Za-z]/g) || []).length };
        eq(mmp.constantAtomCount("[*:1]CC", chem), 2);
    });

    group("mmpdb / atom index resolution");

    test("stripAttachmentLabels removes the mapped dummy", () => {
        eq(mmp.stripAttachmentLabels("[*:1]c1ccccc1"), "c1ccccc1");
        eq(mmp.stripAttachmentLabels("[*:1]C.[*:2]N"), "C.N");
        eq(mmp.stripAttachmentLabels("CCO"), "CCO");
    });

    /**
     * A fake chem adapter over an explicit graph: `matches` is what the
     * substructure query returns, and the molblock is built so the neighbour
     * lookup has something to walk.
     */
    function fakeChem(nAtoms, bondPairs, matches) {
        const lines = ["", "", ""];
        lines.push(
            String(nAtoms).padStart(3, " ") +
                String(bondPairs.length).padStart(3, " ") +
                "  0  0  0  0  0  0  0  0999 V2000"
        );
        for (let i = 0; i < nAtoms; i++) {
            lines.push("    0.0000    0.0000    0.0000 C   0  0");
        }
        for (const [a, b] of bondPairs) {
            lines.push(
                String(a + 1).padStart(3, " ") + String(b + 1).padStart(3, " ") + "  1  0"
            );
        }
        lines.push("M  END");
        const molblock = lines.join("\n");
        return {
            smilesToMolblock: () => molblock,
            matchSmarts: () => matches,
            heavyAtomCount: () => nAtoms,
        };
    }

    test("the variable part is everything the constant does not cover", () => {
        // 0-1-2-3, constant covers 0,1
        const chem = fakeChem(4, [[0, 1], [1, 2], [2, 3]], [{ atoms: [0, 1] }]);
        const out = mmp.resolveAtomIndices("CCCC", "[*:1]CC", chem);
        deepEq(out.constant, [0, 1]);
        deepEq(out.variable, [2, 3]);
        eq(out.matched, true);
        eq(out.ambiguous, false);
    });

    test("with several matches the one with a single external bond wins", () => {
        // 0-1-2-3-4: the match {3,4} is terminal (one external bond),
        // the match {1,2} sits in the middle (two external bonds).
        const chem = fakeChem(
            5,
            [[0, 1], [1, 2], [2, 3], [3, 4]],
            [{ atoms: [1, 2] }, { atoms: [3, 4] }]
        );
        const out = mmp.resolveAtomIndices("CCCCC", "[*:1]CC", chem);
        deepEq(out.constant, [3, 4], "the terminal match is the attached one");
        eq(out.ambiguous, false);
    });

    test("no qualifying match falls back instead of crashing", () => {
        // Both candidate matches are internal, so none has exactly one
        // external bond. Python raises here; we fall back and flag it.
        const chem = fakeChem(
            6,
            [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5]],
            [{ atoms: [1, 2] }, { atoms: [3, 4] }]
        );
        const out = mmp.resolveAtomIndices("CCCCCC", "[*:1]CC", chem);
        eq(out.ambiguous, true);
        deepEq(out.constant, [1, 2], "falls back to the first match");
    });

    test("a multi-fragment constant contributes every piece", () => {
        const chem = fakeChem(4, [[0, 1], [2, 3]], [{ atoms: [0, 1] }]);
        const out = mmp.resolveAtomIndices("CC.CC", "[*:1]C.[*:2]C", chem);
        eq(out.matched, true);
    });

    test("an unmatched constant leaves every atom variable", () => {
        const chem = fakeChem(3, [[0, 1], [1, 2]], []);
        const out = mmp.resolveAtomIndices("CCC", "[*:1]N", chem);
        eq(out.matched, false);
        deepEq(out.variable, [0, 1, 2]);
    });

    test("withNeighbours grows a set by one bond", () => {
        const chem = fakeChem(4, [[0, 1], [1, 2], [2, 3]], []);
        deepEq(mmp.withNeighbours("CCCC", [1], chem), [0, 1, 2]);
        deepEq(mmp.withNeighbours("CCCC", [0], chem), [0, 1]);
    });

    test("resolvePairIndices resolves both members", () => {
        const chem = fakeChem(4, [[0, 1], [1, 2], [2, 3]], [{ atoms: [0, 1] }]);
        const out = mmp.resolvePairIndices("CCCC", "CCCC", "[*:1]CC", chem);
        deepEq(out.first.variable, [2, 3]);
        deepEq(out.second.variable, [2, 3]);
    });

    group("mmpdb / output");

    test("toTsv emits the six columns create_MMPs.py reads", () => {
        const line = mmp.toTsv([
            { smiles1: "Cc1ccccc1", smiles2: "Clc1ccccc1", id1: "a", id2: "b",
              transformation: "[*:1]C>>[*:1]Cl", constant: "[*:1]c1ccccc1" },
        ]);
        const fields = line.split("\t");
        eq(fields.length, 6);
        eq(fields[0], "Cc1ccccc1");
        eq(fields[2], "a");
        eq(fields[4], "[*:1]C>>[*:1]Cl");
    });
})();
