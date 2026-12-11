/* global group, test, ok, eq, deepEq, WISP */
/* Tests for src/shared/features.js. RDKit is replaced by a fake adapter. */
(function () {
    "use strict";

    const feat = WISP.features;

    /**
     * Fake `chem`: `withMol` hands the callback an object with the RDKit
     * methods the feature code calls, so we can assert on the options it
     * passes without instantiating WebAssembly.
     */
    function fakeChem(mol) {
        return {
            withMol: (smiles, fn) => (smiles === "BAD" ? null : fn(mol)),
        };
    }

    const bits = (n, pattern) => {
        let out = "";
        for (let i = 0; i < n; i++) out += pattern(i) ? "1" : "0";
        return out;
    };

    group("features / bit strings");

    test("bitStringToArray converts ones and zeroes", () => {
        deepEq(Array.from(feat.bitStringToArray("1011")), [1, 0, 1, 1]);
    });

    test("bitStringToArray preserves length", () => {
        eq(feat.bitStringToArray(bits(2048, () => false)).length, 2048);
    });

    test("clearNonFinite replaces NaN and Infinity with zero", () => {
        const values = Float64Array.from([1, NaN, Infinity, -Infinity, 2.5]);
        deepEq(Array.from(feat.clearNonFinite(values)), [1, 0, 0, 0, 2.5]);
    });

    group("features / blocks");

    const mol = {
        lastMorgan: null,
        lastRdk: null,
        get_morgan_fp(opts) {
            this.lastMorgan = JSON.parse(opts);
            return bits(2048, (i) => i % 7 === 0);
        },
        get_rdkit_fp(opts) {
            this.lastRdk = JSON.parse(opts);
            return bits(2048, (i) => i % 5 === 0);
        },
        get_maccs_fp() {
            return bits(167, (i) => i % 3 === 0);
        },
        get_descriptors() {
            return JSON.stringify({ amw: 46.07, tpsa: 20.2, bad: NaN, CrippenClogP: -0.0014 });
        },
    };

    test("the Morgan block asks for radius 2 and 2048 bits", () => {
        const f = feat.make(fakeChem(mol));
        const row = f.morgan("CCO");
        eq(row.length, 2048);
        deepEq(mol.lastMorgan, { radius: 2, nBits: 2048 });
    });

    test("the RDK block asks for maxPath 7, as Python did", () => {
        const f = feat.make(fakeChem(mol));
        const row = f.rdk("CCO");
        eq(row.length, 2048);
        deepEq(mol.lastRdk, { maxPath: 7, nBits: 2048 });
    });

    test("the MACCS block is 167 bits wide", () => {
        eq(feat.make(fakeChem(mol)).maccs("CCO").length, 167);
    });

    test("descriptors come back in a stable, sorted order", () => {
        const f = feat.make(fakeChem(mol));
        const first = f.descriptors("CCO");
        const second = f.descriptors("CCN");
        deepEq(f.descriptorNames(), ["CrippenClogP", "amw", "bad", "tpsa"]);
        eq(first.length, second.length);
    });

    test("non-finite descriptor values become zero", () => {
        const f = feat.make(fakeChem(mol));
        const row = f.descriptors("CCO");
        const index = f.descriptorNames().indexOf("bad");
        eq(row[index], 0, "JSON NaN parses as null and must not reach the model");
    });

    test("descriptor rows stay aligned when a molecule yields fewer keys", () => {
        let call = 0;
        const shifting = Object.assign({}, mol, {
            get_descriptors() {
                call++;
                return call === 1
                    ? JSON.stringify({ a: 1, b: 2, c: 3 })
                    : JSON.stringify({ a: 9 });
            },
        });
        const f = feat.make(fakeChem(shifting));
        const first = f.descriptors("X");
        const second = f.descriptors("Y");
        eq(first.length, 3);
        eq(second.length, 3, "projected onto the canonical key order");
        deepEq(Array.from(second), [9, 0, 0]);
    });

    test("a block returns null for a molecule that will not parse", () => {
        const f = feat.make(fakeChem(mol));
        eq(f.morgan("BAD"), null);
        eq(f.descriptors("BAD"), null);
    });

    test("every block is registered with its Python column name", () => {
        const f = feat.make(fakeChem(mol));
        const names = Object.keys(f.blocks).sort();
        deepEq(names, ["MACCS_Fingerprint", "Morgan_Fingerprint 2048Bit 2rad", "RDK_Fingerprint", "descriptors"]);
    });

    group("features / matrices");

    test("computeMatrix stacks rows and reports failures", () => {
        const f = feat.make(fakeChem(mol));
        const out = feat.computeMatrix(["CCO", "BAD", "CCN"], f.morgan);
        eq(out.matrix.length, 2);
        eq(out.width, 2048);
        deepEq(out.failed, [1]);
    });

    test("computeMatrix handles an empty input", () => {
        const f = feat.make(fakeChem(mol));
        const out = feat.computeMatrix([], f.morgan);
        eq(out.matrix.length, 0);
        eq(out.width, 0);
    });
})();
