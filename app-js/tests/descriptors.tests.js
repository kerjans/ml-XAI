/* global group, test, ok, eq, deepEq, WISP */
/*
 * Unit tests for src/shared/descriptors.js.
 *
 * These cover the pure graph maths with hand-built graphs, so they need no
 * RDKit. Whether the values agree with RDKit is settled separately by
 * tests/descriptor-parity.html, which checks all 178 against Python.
 */
(function () {
    "use strict";

    const d = WISP.descriptors;
    const close = (a, b, tol, msg) => {
        if (Math.abs(a - b) > (tol === undefined ? 1e-9 : tol)) {
            throw new Error((msg ? msg + ": " : "") + `expected ${b}, got ${a}`);
        }
    };

    /** Build a graph directly: `z` per atom, `hs` per atom, bonds as pairs. */
    function graph(z, hs, bondPairs, aromaticBonds) {
        const n = z.length;
        const adj = Array.from({ length: n }, () => []);
        const bonds = bondPairs.map(([a, b], i) => {
            adj[a].push(b);
            adj[b].push(a);
            return { a, b, bo: 1, aromatic: Boolean(aromaticBonds && aromaticBonds.includes(i)) };
        });
        return {
            n,
            z: Int32Array.from(z),
            chg: new Int32Array(n),
            impHs: Int32Array.from(hs),
            nRad: new Int32Array(n),
            bonds,
            adj,
            aromaticAtom: new Uint8Array(n),
            rings: [],
        };
    }

    const chain = (count) =>
        graph(
            new Array(count).fill(6),
            new Array(count).fill(0).map((_, i) => (i === 0 || i === count - 1 ? 3 : 2)),
            Array.from({ length: count - 1 }, (_, i) => [i, i + 1])
        );

    const ring = (count, hs) =>
        graph(
            new Array(count).fill(6),
            new Array(count).fill(hs),
            Array.from({ length: count }, (_, i) => [i, (i + 1) % count])
        );

    group("descriptors / helpers");

    test("principal quantum numbers follow the periodic table", () => {
        eq(d.principalQuantumNumber(1), 1);
        eq(d.principalQuantumNumber(6), 2);
        eq(d.principalQuantumNumber(16), 3);
        eq(d.principalQuantumNumber(35), 4);
        eq(d.principalQuantumNumber(53), 5);
    });

    test("bisectRight finds the first bin above a value", () => {
        const bins = [1, 2, 3];
        eq(d.bisectRight(bins, 0), 0);
        eq(d.bisectRight(bins, 1), 1, "equal values go right, as bisect_right does");
        eq(d.bisectRight(bins, 1.5), 1);
        eq(d.bisectRight(bins, 3), 3);
        eq(d.bisectRight(bins, 99), 3);
    });

    test("binnedSum accumulates weights into the right bins", () => {
        const out = d.binnedSum([0, 10], [-5, 5, 50], [1, 2, 4]);
        deepEq(Array.from(out), [1, 2, 4]);
    });

    test("binnedSum returns one more slot than it has boundaries", () => {
        eq(d.binnedSum([1, 2, 3], [], []).length, 4);
    });

    group("descriptors / graph");

    test("buildGraph applies CommonChem defaults", () => {
        const g = d.buildGraph({
            defaults: { atom: { z: 6, impHs: 0, chg: 0, nRad: 0 }, bond: { bo: 1 } },
            molecules: [{
                atoms: [{ impHs: 3 }, { z: 8, impHs: 1 }],
                bonds: [{ atoms: [0, 1] }],
                extensions: [],
            }],
        });
        eq(g.n, 2);
        eq(g.z[0], 6, "the default z is applied");
        eq(g.z[1], 8);
        eq(g.impHs[0], 3);
        eq(g.bonds[0].bo, 1, "the default bond order is applied");
    });

    test("buildGraph reads aromaticity from the rdkit extension", () => {
        const g = d.buildGraph({
            defaults: { atom: {}, bond: {} },
            molecules: [{
                atoms: [{}, {}],
                bonds: [{ atoms: [0, 1] }],
                extensions: [{ name: "rdkitRepresentation", aromaticAtoms: [0], aromaticBonds: [0] }],
            }],
        });
        eq(g.aromaticAtom[0], 1);
        eq(g.bonds[0].aromatic, true);
    });

    test("distanceMatrix gives topological distances", () => {
        const dist = d.distanceMatrix(chain(4));
        eq(dist[0][0], 0);
        eq(dist[0][3], 3);
        eq(dist[1][2], 1);
    });

    test("distanceMatrix marks unreachable atoms as -1", () => {
        const g = graph([6, 6], [3, 3], []);
        eq(d.distanceMatrix(g)[0][1], -1);
    });

    group("descriptors / Kier deltas");

    test("simple deltas are outer electrons minus hydrogens", () => {
        // CC(C)Cl: three carbons then chlorine
        const g = graph([6, 6, 6, 17], [3, 1, 3, 0], [[0, 1], [1, 2], [1, 3]]);
        const n = d.kierDeltas(g, false);
        deepEq(Array.from(n), [1, 3, 1, 7]);
    });

    test("valence deltas correct for the second row and beyond", () => {
        const g = graph([6, 6, 6, 17], [3, 1, 3, 0], [[0, 1], [1, 2], [1, 3]]);
        const v = d.kierDeltas(g, true);
        close(v[3], 7 / 9, 1e-12, "chlorine: (7-0)/(17-7-1)");
        deepEq(Array.from(v.slice(0, 3)), [1, 3, 1], "first-row atoms are unchanged");
    });

    group("descriptors / Chi connectivity");

    test("Chi0 sums one over the square root of each delta", () => {
        const g = graph([6, 6, 6, 17], [3, 1, 3, 0], [[0, 1], [1, 2], [1, 3]]);
        const v = d.kierDeltas(g, true);
        // RDKit gives Chi0v = 3.7112436882173077 for CC(C)Cl
        close(d.chiN(g, v, 0), 3.7112436882173077, 1e-9);
    });

    test("Chi1 and Chi2 match RDKit on CC(C)Cl", () => {
        const g = graph([6, 6, 6, 17], [3, 1, 3, 0], [[0, 1], [1, 2], [1, 3]]);
        const n = d.kierDeltas(g, false);
        close(d.chiN(g, n, 1), 1.372918428615244, 1e-9, "Chi1n");
        close(d.chiN(g, n, 2), 1.0137860496616107, 1e-9, "Chi2n");
    });

    test("butane matches RDKit", () => {
        const g = chain(4);
        const n = d.kierDeltas(g, false);
        close(d.chiN(g, n, 2), 1.0, 1e-9, "Chi2n");
        close(d.chiN(g, n, 3), 0.5, 1e-9, "Chi3n");
        close(d.chiN(g, n, 4), 0.0, 1e-9, "no 4-bond path exists");
    });

    test("a ring closing onto its start counts the shared atom once", () => {
        // cyclopropane: RDKit Chi3n = 0.35355 = 1/sqrt(2*2*2), not 1/sqrt(2^4)
        const g = ring(3, 2);
        const n = d.kierDeltas(g, false);
        close(d.chiN(g, n, 3), 0.3535533905932738, 1e-9);
    });

    test("cyclobutane matches RDKit", () => {
        const g = ring(4, 2);
        const n = d.kierDeltas(g, false);
        close(d.chiN(g, n, 2), 1.4142135623730951, 1e-9, "Chi2n");
        close(d.chiN(g, n, 3), 1.0, 1e-9, "Chi3n");
        close(d.chiN(g, n, 4), 0.25, 1e-9, "Chi4n, the whole ring");
    });

    test("benzene matches RDKit", () => {
        const g = ring(6, 1);
        const n = d.kierDeltas(g, false);
        close(d.chiN(g, n, 2), 1.1547005383792515, 1e-9, "Chi2n");
        close(d.chiN(g, n, 3), 0.6666666666666666, 1e-9, "Chi3n");
        close(d.chiN(g, n, 4), 0.3849001794597505, 1e-9, "Chi4n");
    });

    test("a path never reuses a bond", () => {
        // Two atoms, one bond: there is no 2-bond path back and forth.
        const g = graph([6, 6], [3, 3], [[0, 1]]);
        const n = d.kierDeltas(g, false);
        close(d.chiN(g, n, 2), 0, 1e-12);
    });

    group("descriptors / EState");

    test("EState indices sum to the sum of the intrinsic states", () => {
        // The perturbation terms cancel pairwise, so the totals must agree.
        const g = chain(5);
        const values = d.eStateIndices(g);
        let total = 0;
        for (const v of values) total += v;
        // intrinsic state for a chain carbon: ((4/4)*dv + 1)/degree
        const intrinsic = [
            ((4 / 4) * (4 - 3) + 1) / 1,
            ((4 / 4) * (4 - 2) + 1) / 2,
            ((4 / 4) * (4 - 2) + 1) / 2,
            ((4 / 4) * (4 - 2) + 1) / 2,
            ((4 / 4) * (4 - 3) + 1) / 1,
        ].reduce((a, b) => a + b, 0);
        close(total, intrinsic, 1e-9);
    });

    test("a symmetric molecule has symmetric EState indices", () => {
        const values = d.eStateIndices(chain(4));
        close(values[0], values[3], 1e-12);
        close(values[1], values[2], 1e-12);
    });

    test("terminal atoms score above internal ones in an alkane", () => {
        const values = d.eStateIndices(chain(5));
        ok(values[0] > values[2], `${values[0]} vs ${values[2]}`);
    });

    group("descriptors / Labute surface area");

    test("the contribution array has one slot per atom plus hydrogen", () => {
        const g = chain(3);
        eq(d.labuteContribs(g, true).length, g.n + 1);
    });

    test("every atom contributes a positive area", () => {
        const vi = d.labuteContribs(chain(4), true);
        for (let i = 1; i < vi.length; i++) ok(vi[i] > 0, `atom ${i} got ${vi[i]}`);
    });

    test("a bigger molecule has more surface", () => {
        const sum = (g) => d.labuteContribs(g, true).reduce((a, b) => a + b, 0);
        ok(sum(chain(6)) > sum(chain(3)));
    });
})();
