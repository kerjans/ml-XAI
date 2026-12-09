/* global group, test, ok, eq, deepEq, WISP */
/*
 * Unit tests for src/shared/attribution.js.
 *
 * The chemistry and the model are both injected, so these run on a fake
 * molecule world where the right answer is known exactly.
 */
(function () {
    "use strict";

    const attr = WISP.attribution;
    const close = (a, b, tol, msg) => {
        if (Math.abs(a - b) > (tol === undefined ? 1e-9 : tol)) {
            throw new Error((msg ? msg + ": " : "") + `expected ${b}, got ${a}`);
        }
    };

    /**
     * A fake chem adapter over a toy "molecule" that is just a string of
     * element letters, one per atom. The molblock round trip is simulated by
     * WISP.molblock on a real V2000 block built from those letters.
     */
    function fakeChem(options) {
        const opts = options || {};
        const reject = opts.reject || (() => false);

        const toMolblock = (smiles) => {
            const symbols = smiles.split("");
            const lines = ["", "     TEST          2D", ""];
            lines.push(
                String(symbols.length).padStart(3, " ") +
                    String(Math.max(0, symbols.length - 1)).padStart(3, " ") +
                    "  0  0  0  0  0  0  0  0999 V2000"
            );
            for (const symbol of symbols) {
                lines.push("    0.0000    0.0000    0.0000 " + symbol.padEnd(3, " ") + " 0  0");
            }
            for (let i = 1; i < symbols.length; i++) {
                lines.push(
                    String(i).padStart(3, " ") + String(i + 1).padStart(3, " ") + "  1  0"
                );
            }
            lines.push("M  END");
            return lines.join("\n");
        };

        const fromMolblock = (molblock) => {
            const parsed = WISP.molblock.parse(molblock);
            if (!parsed.valid) return null;
            const smiles = parsed.atoms.map((a) => a.symbol).join("");
            return reject(smiles) ? null : smiles;
        };

        return { smilesToMolblock: toMolblock, molblockToSmiles: fromMolblock };
    }

    group("attribution / mutations");

    test("the organic subset matches atom_attributor_vec.py", () => {
        deepEq(attr.ORGANIC_ATOM_SYMBOLS, ["H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Br", "I"]);
    });

    test("every atom is mutated to every other element", () => {
        const mutations = attr.mutateAtoms("CC", fakeChem(), ["C", "N", "O"]);
        // 2 atoms x 2 alternatives each
        eq(mutations.length, 4);
        deepEq(mutations.map((m) => m.smiles).sort(), ["CN", "CO", "NC", "OC"]);
    });

    test("an atom is never mutated to what it already is", () => {
        const mutations = attr.mutateAtoms("C", fakeChem(), ["C", "N"]);
        eq(mutations.length, 1);
        eq(mutations[0].to, "N");
    });

    test("mutations that will not parse are skipped", () => {
        const chem = fakeChem({ reject: (s) => s.indexOf("O") >= 0 });
        const mutations = attr.mutateAtoms("CC", chem, ["C", "N", "O"]);
        eq(mutations.length, 2, "only the nitrogen mutants survive");
        ok(mutations.every((m) => m.to === "N"));
    });

    test("each mutation records which atom it changed", () => {
        const mutations = attr.mutateAtoms("CC", fakeChem(), ["C", "N"]);
        deepEq(mutations.map((m) => m.atomIndex).sort(), [0, 1]);
    });

    test("the molecule is restored between atoms", () => {
        // If the previous atom were left mutated, "NN" would appear.
        const mutations = attr.mutateAtoms("CC", fakeChem(), ["C", "N"]);
        ok(!mutations.some((m) => m.smiles === "NN"), "mutations must be independent");
    });

    test("an unparseable molecule yields nothing", () => {
        const chem = { smilesToMolblock: () => null, molblockToSmiles: () => null };
        deepEq(attr.mutateAtoms("CC", chem, ["C", "N"]), []);
    });

    group("attribution / scoring");

    /** A model that counts nitrogens: each N adds 1. */
    const countNitrogens = (smilesList) => {
        const map = new Map();
        for (const smiles of smilesList) {
            map.set(smiles, (smiles.match(/N/g) || []).length);
        }
        return map;
    };

    test("an atom that is not nitrogen scores negatively under a nitrogen counter", () => {
        // Original CC scores 0; mutating either atom to N scores 1, so the
        // drop (original - mutant) is -1.
        const molecules = [{ smiles: "CC", atoms: 2 }];
        const out = attr.attributeChunk(molecules, fakeChem(), countNitrogens, ["C", "N"]);
        close(out[0][0], -1);
        close(out[0][1], -1);
    });

    test("a nitrogen scores positively under a nitrogen counter", () => {
        // NC scores 1; mutating the N to C gives 0, a drop of +1.
        const molecules = [{ smiles: "NC", atoms: 2 }];
        const out = attr.attributeChunk(molecules, fakeChem(), countNitrogens, ["C", "N"]);
        close(out[0][0], 1, 1e-9, "the nitrogen carries the signal");
        close(out[0][1], -1, 1e-9, "the carbon does not");
    });

    test("an atom with no valid mutant scores zero", () => {
        const chem = fakeChem({ reject: () => true });
        const molecules = [{ smiles: "CC", atoms: 2 }];
        const out = attr.attributeChunk(molecules, chem, countNitrogens, ["C", "N"]);
        deepEq(Array.from(out[0]), [0, 0]);
    });

    test("attributions average over an atom's mutants", () => {
        // From C: mutating to N gives +1 to the count, to O gives 0.
        // drops are -1 and 0, so the mean is -0.5.
        const molecules = [{ smiles: "C", atoms: 1 }];
        const out = attr.attributeChunk(molecules, fakeChem(), countNitrogens, ["C", "N", "O"]);
        close(out[0][0], -0.5);
    });

    test("a molecule the model cannot score comes back all zeros", () => {
        const molecules = [{ smiles: "CC", atoms: 2 }];
        const predict = () => new Map();
        deepEq(Array.from(attr.attributeChunk(molecules, fakeChem(), predict, ["C", "N"])[0]), [0, 0]);
    });

    test("chunking does not change the answer", () => {
        const molecules = [
            { smiles: "CC", atoms: 2 },
            { smiles: "NC", atoms: 2 },
            { smiles: "CN", atoms: 2 },
        ];
        const whole = attr.attributeMolecules(molecules, fakeChem(), countNitrogens, { chunkSize: 10, symbols: ["C", "N"] });
        const split = attr.attributeMolecules(molecules, fakeChem(), countNitrogens, { chunkSize: 1, symbols: ["C", "N"] });
        deepEq(whole.map((r) => Array.from(r)), split.map((r) => Array.from(r)));
    });

    test("progress is reported per chunk", () => {
        const molecules = Array.from({ length: 5 }, () => ({ smiles: "CC", atoms: 2 }));
        const seen = [];
        attr.attributeMolecules(molecules, fakeChem(), countNitrogens, {
            chunkSize: 2,
            symbols: ["C", "N"],
            onProgress: (done, total) => seen.push([done, total]),
        });
        deepEq(seen, [[2, 5], [4, 5], [5, 5]]);
    });

    group("attribution / normalisation");

    test("dividing by the pooled sigma leaves unit spread", () => {
        const rows = [Float64Array.from([-2, 2]), Float64Array.from([-2, 2])];
        const out = attr.normalizeByGlobalStd(rows);
        close(out.std, 2, 1e-9);
        deepEq(Array.from(out.attributions[0]), [-1, 1]);
    });

    test("normalisation is global, not per molecule", () => {
        // One molecule is ten times the other; that ratio must survive.
        const rows = [Float64Array.from([1, -1]), Float64Array.from([10, -10])];
        const out = attr.normalizeByGlobalStd(rows);
        const ratio = out.attributions[1][0] / out.attributions[0][0];
        close(ratio, 10, 1e-9, "relative magnitudes are preserved across molecules");
    });

    test("all-zero attributions are left alone", () => {
        const rows = [Float64Array.from([0, 0])];
        const out = attr.normalizeByGlobalStd(rows);
        eq(out.std, 0);
        deepEq(Array.from(out.attributions[0]), [0, 0]);
    });

    test("an empty input is handled", () => {
        eq(attr.normalizeByGlobalStd([]).std, 0);
    });
})();
