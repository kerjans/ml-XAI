/* global group, test, ok, eq, deepEq, WISP */
/*
 * Unit tests for src/shared/gasteiger.js.
 *
 * Hand-built graphs, no RDKit. Agreement with RDKit's actual charges is
 * checked by tests/descriptor-parity.html.
 */
(function () {
    "use strict";

    const g = WISP.gasteiger;
    const close = (a, b, tol, msg) => {
        if (Math.abs(a - b) > (tol === undefined ? 1e-9 : tol)) {
            throw new Error((msg ? msg + ": " : "") + `expected ${b}, got ${a}`);
        }
    };

    /** @param {number[]} z @param {number[]} hs @param {number[]} chg */
    function mol(z, hs, bondSpecs, chg) {
        const n = z.length;
        const adj = Array.from({ length: n }, () => []);
        const bonds = bondSpecs.map(([a, b, bo, aromatic]) => {
            adj[a].push(b);
            adj[b].push(a);
            return { a, b, bo: bo || 1, aromatic: Boolean(aromatic) };
        });
        const aromaticAtom = new Uint8Array(n);
        bonds.forEach((bond) => {
            if (bond.aromatic) {
                aromaticAtom[bond.a] = 1;
                aromaticAtom[bond.b] = 1;
            }
        });
        return {
            n,
            z: Int32Array.from(z),
            chg: Int32Array.from(chg || new Array(n).fill(0)),
            impHs: Int32Array.from(hs),
            nRad: new Int32Array(n),
            bonds,
            adj,
            aromaticAtom,
            rings: [],
        };
    }

    group("gasteiger / parameters");

    test("the table carries RDKit's published values", () => {
        deepEq(g.PARAMS["H|*"], [7.17, 6.24, -0.56]);
        deepEq(g.PARAMS["C|sp3"], [7.98, 9.18, 1.88]);
        deepEq(g.PARAMS["O|sp2"], [17.07, 13.79, 0.47]);
        deepEq(g.PARAMS["S|so2"], [12.0, 10.81, 1.2]);
    });

    test("the constants match GasteigerParams.h", () => {
        eq(g.IONXH, 20.02);
        eq(g.DAMP, 0.5);
        eq(g.DAMP_SCALE, 0.5);
        eq(g.DEFAULT_ITERATIONS, 12);
    });

    test("an unknown element falls back to the null parameters", () => {
        deepEq(g.lookupParams(92, "sp3"), [0, 0, 0], "uranium is not in the table");
    });

    test("a known element falls back across hybridizations", () => {
        deepEq(g.lookupParams(9, "sp2"), g.PARAMS["F|sp3"], "fluorine has only sp3");
    });

    group("gasteiger / hybridization");

    test("saturated carbon is sp3 and alkene carbon is sp2", () => {
        const ethane = mol([6, 6], [3, 3], [[0, 1]]);
        deepEq(g.perceiveModes(ethane), ["sp3", "sp3"]);
        const ethene = mol([6, 6], [2, 2], [[0, 1, 2]]);
        deepEq(g.perceiveModes(ethene), ["sp2", "sp2"]);
    });

    test("alkyne carbon is sp", () => {
        const ethyne = mol([6, 6], [1, 1], [[0, 1, 3]]);
        deepEq(g.perceiveModes(ethyne), ["sp", "sp"]);
    });

    test("an isolated alcohol oxygen stays sp3", () => {
        // CCO
        const ethanol = mol([6, 6, 8], [3, 2, 1], [[0, 1], [1, 2]]);
        eq(g.perceiveModes(ethanol)[2], "sp3");
    });

    test("an oxygen next to a carbonyl is promoted to sp2", () => {
        // CC(=O)O — the acid -OH, which RDKit calls SP2
        const acid = mol([6, 6, 8, 8], [3, 0, 0, 1], [[0, 1], [1, 2, 2], [1, 3]]);
        const modes = g.perceiveModes(acid);
        eq(modes[2], "sp2", "the carbonyl oxygen");
        eq(modes[3], "sp2", "the hydroxyl oxygen, by conjugation");
    });

    test("an oxygen on an aromatic ring is promoted to sp2", () => {
        // c1ccccc1O, abbreviated to one aromatic bond
        const phenol = mol([6, 6, 8], [1, 1, 1], [[0, 1, 1, true], [1, 2]]);
        eq(g.perceiveModes(phenol)[2], "sp2");
    });

    test("phosphorus with four connections is sp3, not sp2", () => {
        // P(=S)(O)(O)O: one double bond, but four neighbours
        const thiophosphate = mol(
            [15, 16, 8, 8, 8],
            [0, 0, 1, 1, 1],
            [[0, 1, 2], [0, 2], [0, 3], [0, 4]]
        );
        eq(g.perceiveModes(thiophosphate)[0], "sp3");
    });

    test("a thioether next to a hypervalent centre stays sp3", () => {
        // RDKit does not conjugate through phosphorus.
        const m = mol([15, 16, 16, 6], [0, 0, 0, 3], [[0, 1, 2], [0, 2], [2, 3]]);
        eq(g.perceiveModes(m)[2], "sp3", "the thioether sulfur");
    });

    group("gasteiger / charges");

    test("a symmetric molecule has symmetric charges", () => {
        const ethane = mol([6, 6], [3, 3], [[0, 1]]);
        const q = g.charges(ethane);
        close(q[0], q[1], 1e-12);
    });

    test("the electronegative atom carries the negative charge", () => {
        const ethanol = mol([6, 6, 8], [3, 2, 1], [[0, 1], [1, 2]]);
        const q = g.charges(ethanol);
        ok(q[2] < 0, "oxygen is negative: " + q[2]);
        ok(q[1] > 0, "the carbon bonded to it is positive: " + q[1]);
    });

    test("charges are reproducible", () => {
        const m = mol([6, 8], [3, 1], [[0, 1]]);
        deepEq(Array.from(g.charges(m)), Array.from(g.charges(m)));
    });

    test("more iterations converge rather than diverge", () => {
        const m = mol([6, 8], [3, 1], [[0, 1]]);
        const a = g.charges(m, 6);
        const b = g.charges(m, 12);
        ok(Math.abs(a[1] - b[1]) < 0.01, `6 and 12 iterations should agree closely: ${a[1]} vs ${b[1]}`);
    });

    test("zero iterations leaves the formal charges in place", () => {
        const m = mol([7, 6], [0, 3], [[0, 1]], [1, 0]);
        const q = g.charges(m, 0);
        close(q[0], 1, 1e-12);
        close(q[1], 0, 1e-12);
    });

    group("gasteiger / conjugated formal charges");

    test("a carboxylate spreads its charge over both oxygens", () => {
        // CC(=O)[O-]
        const acetate = mol(
            [6, 6, 8, 8],
            [3, 0, 0, 0],
            [[0, 1], [1, 2, 2], [1, 3]],
            [0, 0, 0, -1]
        );
        const q = new Float64Array(acetate.n);
        g.splitChargeConjugated(acetate, q);
        close(q[2], -0.5, 1e-12, "the carbonyl oxygen takes half");
        close(q[3], -0.5, 1e-12, "the charged oxygen keeps half");
    });

    test("an isolated charge is left alone", () => {
        // quaternary ammonium: nothing conjugated to share with
        const quat = mol(
            [7, 6, 6, 6, 6],
            [0, 3, 3, 3, 3],
            [[0, 1], [0, 2], [0, 3], [0, 4]],
            [1, 0, 0, 0, 0]
        );
        const q = new Float64Array(quat.n);
        g.splitChargeConjugated(quat, q);
        close(q[0], 1, 1e-12);
    });

    test("a neutral molecule is untouched", () => {
        const ethanol = mol([6, 6, 8], [3, 2, 1], [[0, 1], [1, 2]]);
        const q = new Float64Array(ethanol.n);
        g.splitChargeConjugated(ethanol, q);
        deepEq(Array.from(q), [0, 0, 0]);
    });
})();
