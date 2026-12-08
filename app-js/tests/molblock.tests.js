/* global group, test, ok, eq, deepEq, WISP */
/* Tests for src/shared/molblock.js — pure string <-> object work, no RDKit. */
(function () {
    "use strict";

    const mb = WISP.molblock;

    /** Build a V2000 atom line at the exact column offsets. */
    function atomLine(symbol, charge) {
        return (
            "    0.0000    0.0000    0.0000 " +
            symbol.padEnd(3, " ") +
            " 0" +
            String(charge || 0).padStart(3, " ")
        );
    }

    function bondLine(a, b, order, stereo) {
        return (
            String(a).padStart(3, " ") +
            String(b).padStart(3, " ") +
            String(order).padStart(3, " ") +
            String(stereo || 0).padStart(3, " ")
        );
    }

    function build(atoms, bonds, props) {
        const lines = ["", "     WISP-JS          2D", ""];
        lines.push(
            String(atoms.length).padStart(3, " ") +
                String(bonds.length).padStart(3, " ") +
                "  0  0  0  0  0  0  0  0999 V2000"
        );
        for (const a of atoms) lines.push(atomLine(a.symbol, a.chargeCode));
        for (const b of bonds) lines.push(bondLine(b.a, b.b, b.order, b.stereo));
        for (const p of props || []) lines.push(p);
        lines.push("M  END");
        return lines.join("\n");
    }

    // acetate: C-C(=O)-[O-]
    const ACETATE = build(
        [{ symbol: "C" }, { symbol: "C" }, { symbol: "O" }, { symbol: "O" }],
        [
            { a: 1, b: 2, order: 1 },
            { a: 2, b: 3, order: 2 },
            { a: 2, b: 4, order: 1 },
        ],
        ["M  CHG  1   4  -1"]
    );

    // tetramethylammonium: [N+](C)(C)(C)C
    const QUAT_N = build(
        [{ symbol: "N" }, { symbol: "C" }, { symbol: "C" }, { symbol: "C" }, { symbol: "C" }],
        [
            { a: 1, b: 2, order: 1 },
            { a: 1, b: 3, order: 1 },
            { a: 1, b: 4, order: 1 },
            { a: 1, b: 5, order: 1 },
        ],
        ["M  CHG  1   1   1"]
    );

    group("molblock / parsing");

    test("parse reads the counts, atoms and bonds", () => {
        const parsed = mb.parse(ACETATE);
        ok(parsed.valid);
        eq(parsed.atoms.length, 4);
        eq(parsed.bonds.length, 3);
        eq(parsed.atoms[0].symbol, "C");
        eq(parsed.atoms[3].symbol, "O");
        eq(parsed.bonds[1].order, 2);
    });

    test("parse rejects truncated input", () => {
        eq(mb.parse("").valid, false);
        eq(mb.parse("a\nb\nc").valid, false);
        eq(mb.parse(["", "", "", "  9  9  0  0", "short"].join("\n")).valid, false);
    });

    test("serialize round-trips a molblock", () => {
        const again = mb.parse(mb.serialize(mb.parse(ACETATE)));
        eq(again.atoms.length, 4);
        eq(again.bonds.length, 3);
        eq(again.atoms[3].symbol, "O");
        deepEq(Array.from(mb.getCharges(again).entries()), [[3, -1]]);
    });

    test("serialize keeps bond fields at their column offsets", () => {
        // 3 header lines + counts + 4 atoms = the bond block starts at line 8.
        const lines = mb.serialize(mb.parse(ACETATE)).split("\n");
        eq(lines[8].slice(0, 3), "  1", "first bond, atom a");
        eq(lines[8].slice(3, 6), "  2", "first bond, atom b");
        eq(lines[9].slice(6, 9), "  2", "second bond is the C=O double bond");
    });

    group("molblock / charges");

    test("getCharges reads M CHG lines", () => {
        deepEq(Array.from(mb.getCharges(mb.parse(ACETATE)).entries()), [[3, -1]]);
    });

    test("getCharges falls back to legacy atom-block codes", () => {
        const legacy = build([{ symbol: "O", chargeCode: 5 }], [], []);
        deepEq(Array.from(mb.getCharges(mb.parse(legacy)).entries()), [[0, -1]]);
    });

    test("an M CHG line overrides the legacy codes entirely", () => {
        const both = build([{ symbol: "O", chargeCode: 5 }, { symbol: "N" }], [], ["M  CHG  1   2   1"]);
        deepEq(Array.from(mb.getCharges(mb.parse(both)).entries()), [[1, 1]]);
    });

    test("setCharges rewrites the property block", () => {
        const parsed = mb.parse(ACETATE);
        mb.setCharges(parsed, new Map([[0, 1]]));
        const text = mb.serialize(parsed);
        eq((text.match(/M  CHG/g) || []).length, 1);
        deepEq(Array.from(mb.getCharges(mb.parse(text)).entries()), [[0, 1]]);
    });

    test("setCharges with an empty map removes all charges", () => {
        const parsed = mb.parse(ACETATE);
        mb.setCharges(parsed, new Map());
        eq(mb.serialize(parsed).includes("M  CHG"), false);
    });

    group("molblock / valence and neutralisation");

    test("bondOrderSum totals the bonds at an atom", () => {
        const parsed = mb.parse(ACETATE);
        eq(mb.bondOrderSum(parsed, 0), 1, "terminal methyl carbon");
        eq(mb.bondOrderSum(parsed, 1), 4, "carboxyl carbon: 1 + 2 + 1");
        eq(mb.bondOrderSum(parsed, 3), 1, "charged oxygen");
    });

    test("bondOrderSum rounds aromatic bonds up", () => {
        const aromatic = build(
            [{ symbol: "C" }, { symbol: "C" }, { symbol: "C" }],
            [
                { a: 1, b: 2, order: 4 },
                { a: 1, b: 3, order: 4 },
            ],
            []
        );
        eq(mb.bondOrderSum(mb.parse(aromatic), 0), 3, "1.5 + 1.5");
    });

    test("a carboxylate oxygen is neutralisable", () => {
        deepEq(mb.neutralisableAtoms(mb.parse(ACETATE)), [3]);
    });

    test("a quaternary ammonium nitrogen is NOT neutralisable", () => {
        deepEq(mb.neutralisableAtoms(mb.parse(QUAT_N)), [], "four bonds exceeds nitrogen's valence of 3");
    });

    test("neutralise removes only the allowed charges", () => {
        const acetate = mb.parse(ACETATE);
        const a = mb.neutralise(acetate);
        eq(a.removed, 1);
        eq(mb.getCharges(acetate).size, 0);

        const quat = mb.parse(QUAT_N);
        const q = mb.neutralise(quat);
        eq(q.removed, 0);
        deepEq(Array.from(mb.getCharges(quat).entries()), [[0, 1]]);
    });

    test("an unknown element is never neutralised", () => {
        const exotic = build([{ symbol: "Zn" }], [], ["M  CHG  1   1   2"]);
        deepEq(mb.neutralisableAtoms(mb.parse(exotic)), []);
    });

    // nitromethane: C-[N+](=O)-[O-]
    const NITRO = build(
        [{ symbol: "C" }, { symbol: "N" }, { symbol: "O" }, { symbol: "O" }],
        [
            { a: 1, b: 2, order: 1 },
            { a: 2, b: 3, order: 2 },
            { a: 2, b: 4, order: 1 },
        ],
        ["M  CHG  2   2   1   4  -1"]
    );

    test("a nitro group is left alone: its charges are a bonded pair", () => {
        // The oxygen passes the valence test, but stripping its charge would
        // turn [N+](=O)[O-] into [N+](=O)O, a different molecule. Caught by a
        // parity run against Python.
        deepEq(mb.neutralisableAtoms(mb.parse(NITRO)), []);
        const parsed = mb.parse(NITRO);
        eq(mb.neutralise(parsed).removed, 0);
        eq(mb.getCharges(parsed).size, 2, "both charges survive");
    });

    test("a separated zwitterion is still neutralised", () => {
        // [NH3+]-C-C-[O-]: opposite charges, but not bonded to each other.
        const zwitterion = build(
            [{ symbol: "N" }, { symbol: "C" }, { symbol: "C" }, { symbol: "O" }],
            [
                { a: 1, b: 2, order: 1 },
                { a: 2, b: 3, order: 1 },
                { a: 3, b: 4, order: 1 },
            ],
            ["M  CHG  2   1   1   4  -1"]
        );
        deepEq(mb.neutralisableAtoms(mb.parse(zwitterion)), [0, 3]);
    });

    test("neighbourIndices finds bonded atoms in both directions", () => {
        const parsed = mb.parse(NITRO);
        deepEq(mb.neighbourIndices(parsed, 1).sort(), [0, 2, 3], "nitrogen has three neighbours");
        deepEq(mb.neighbourIndices(parsed, 0), [1]);
    });

    group("molblock / isotopes, stereo, atoms");

    test("removeIsotopes drops M ISO lines and the mass diff", () => {
        const iso = build([{ symbol: "C" }], [], ["M  ISO  1   1  13"]);
        const parsed = mb.parse(iso);
        parsed.atoms[0].massDiff = 1;
        mb.removeIsotopes(parsed);
        eq(parsed.atoms[0].massDiff, 0);
        eq(mb.serialize(parsed).includes("M  ISO"), false);
    });

    test("clearBondStereo zeroes wedge and hash flags", () => {
        const wedged = build(
            [{ symbol: "C" }, { symbol: "O" }],
            [{ a: 1, b: 2, order: 1, stereo: 1 }],
            []
        );
        const parsed = mb.parse(wedged);
        eq(parsed.bonds[0].stereo, 1);
        mb.clearBondStereo(parsed);
        eq(parsed.bonds[0].stereo, 0);
        eq(mb.parse(mb.serialize(parsed)).bonds[0].stereo, 0);
    });

    test("setAtomSymbol changes an element in place", () => {
        const parsed = mb.parse(ACETATE);
        eq(mb.getAtomSymbol(parsed, 0), "C");
        mb.setAtomSymbol(parsed, 0, "N");
        eq(mb.getAtomSymbol(parsed, 0), "N");
        eq(mb.parse(mb.serialize(parsed)).atoms[0].symbol, "N");
    });

    test("setAtomSymbol ignores out-of-range indices", () => {
        const parsed = mb.parse(ACETATE);
        mb.setAtomSymbol(parsed, 99, "N");
        eq(parsed.atoms.length, 4);
    });

    test("two-letter symbols keep their column width", () => {
        const parsed = mb.parse(ACETATE);
        mb.setAtomSymbol(parsed, 0, "Cl");
        const line = mb.serialize(parsed).split("\n")[4];
        eq(line.slice(31, 34), "Cl ");
        eq(mb.parse(mb.serialize(parsed)).atoms[0].symbol, "Cl");
    });
})();
