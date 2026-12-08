/*
 * Feature blocks.
 *
 * Classic script, dual-loaded. RDKit is reached through an injected `chem`
 * adapter exposing `withMol(smiles, fn)`.
 *
 * Reference: ml_helper.py. Three of the four blocks map directly onto RDKit.js
 * calls, which were verified against the running WASM rather than the shipped
 * typings (the typings under-report the API — see ROADMAP §3):
 *
 *   Morgan_Fingerprint 2048Bit 2rad   get_morgan_fp({radius:2, nBits:2048})
 *   RDK_Fingerprint                   get_rdkit_fp({maxPath:7, nBits:2048})
 *   MACCS_Fingerprint                 get_maccs_fp()            167 bits
 *   "mordred"                         get_descriptors()         see below
 *
 * The descriptor block is the one real gap. Python used all of
 * `Chem.Descriptors.descList` (~210 descriptors); RDKit.js exposes 43. The
 * difference is not a WASM limitation — descList is assembled in Python, with
 * the fr_* fragment counts coming from SMARTS queries and qed/BertzCT/the VSA
 * families implemented in Python — so no build of the C++ library exposes it.
 * Consequence: feature-importance labels and model selection will differ from
 * the Python version. Documented, not hidden.
 */
(function (scope) {
    "use strict";

    const WISP = (scope.WISP = scope.WISP || {});

    const MORGAN_BITS = 2048;
    const MORGAN_RADIUS = 2;
    const RDK_BITS = 2048;
    const RDK_MAX_PATH = 7;

    /**
     * Turn a "0101..." bit string into a numeric array.
     * Python stored these as arrays of the *characters* '0'/'1' and let
     * StandardScaler coerce them; we go straight to numbers.
     * @param {string} bits
     */
    function bitStringToArray(bits) {
        const out = new Float64Array(bits.length);
        for (let i = 0; i < bits.length; i++) out[i] = bits.charCodeAt(i) === 49 ? 1 : 0;
        return out;
    }

    /** Replace non-finite values with 0, as _clear_non_finite_values did. */
    function clearNonFinite(values) {
        for (let i = 0; i < values.length; i++) {
            if (!Number.isFinite(values[i])) values[i] = 0;
        }
        return values;
    }

    /**
     * Build the extractors.
     * @param {{withMol: (smiles: string, fn: (mol: any) => any) => any}} chem
     */
    function make(chem) {
        /** Canonical descriptor key order, fixed on first successful call. */
        let descriptorKeys = null;

        /** @param {string} smiles */
        function morgan(smiles) {
            const bits = chem.withMol(smiles, (mol) =>
                mol.get_morgan_fp(JSON.stringify({ radius: MORGAN_RADIUS, nBits: MORGAN_BITS }))
            );
            return bits ? bitStringToArray(bits) : null;
        }

        /** @param {string} smiles */
        function rdk(smiles) {
            const bits = chem.withMol(smiles, (mol) =>
                mol.get_rdkit_fp(JSON.stringify({ maxPath: RDK_MAX_PATH, nBits: RDK_BITS }))
            );
            return bits ? bitStringToArray(bits) : null;
        }

        /** @param {string} smiles */
        function maccs(smiles) {
            const bits = chem.withMol(smiles, (mol) => mol.get_maccs_fp());
            return bits ? bitStringToArray(bits) : null;
        }

        /**
         * The descriptor block.
         *
         * When `WISP.descriptors` is loaded this is the full ported set — 178
         * descriptors matching RDKit, rather than the 43 RDKit.js exposes
         * directly. It falls back to the native set if the module is absent.
         *
         * @param {string} smiles
         */
        function descriptors(smiles) {
            let parsed = null;

            if (WISP.descriptors && chem.molJson) {
                parsed = WISP.descriptors.compute(smiles, chem, {
                    native: chem.withMol(smiles, (mol) => {
                        try {
                            return JSON.parse(mol.get_descriptors());
                        } catch (err) {
                            return null;
                        }
                    }),
                });
            }

            if (!parsed) {
                const raw = chem.withMol(smiles, (mol) => mol.get_descriptors());
                if (!raw) return null;
                try {
                    parsed = JSON.parse(raw);
                } catch (err) {
                    return null;
                }
            }

            if (!descriptorKeys) descriptorKeys = Object.keys(parsed).sort();

            // Project onto the canonical key order so every row lines up, even
            // if a molecule yields a different key set.
            const out = new Float64Array(descriptorKeys.length);
            for (let i = 0; i < descriptorKeys.length; i++) {
                const value = parsed[descriptorKeys[i]];
                out[i] = typeof value === "number" ? value : 0;
            }
            return clearNonFinite(out);
        }

        return {
            /** Names match the Python column names so logs stay comparable. */
            blocks: {
                "Morgan_Fingerprint 2048Bit 2rad": { compute: morgan, width: MORGAN_BITS },
                RDK_Fingerprint: { compute: rdk, width: RDK_BITS },
                MACCS_Fingerprint: { compute: maccs, width: 167 },
                descriptors: { compute: descriptors, width: () => (descriptorKeys ? descriptorKeys.length : 0) },
            },
            morgan,
            rdk,
            maccs,
            descriptors,
            descriptorNames: () => (descriptorKeys ? descriptorKeys.slice() : []),
        };
    }

    /**
     * Compute one block for many molecules.
     * Returns the matrix plus the indices that failed, so callers can drop
     * those rows rather than silently feeding zeros to a model.
     *
     * @param {string[]} smilesList
     * @param {(s: string) => Float64Array | null} compute
     */
    function computeMatrix(smilesList, compute) {
        /** @type {Float64Array[]} */
        const matrix = [];
        /** @type {number[]} */
        const failed = [];
        smilesList.forEach((smiles, i) => {
            const row = compute(smiles);
            if (row) matrix.push(row);
            else failed.push(i);
        });
        return { matrix, failed, width: matrix.length ? matrix[0].length : 0 };
    }

    WISP.features = {
        MORGAN_BITS,
        MORGAN_RADIUS,
        RDK_BITS,
        RDK_MAX_PATH,
        bitStringToArray,
        clearNonFinite,
        make,
        computeMatrix,
    };
})(self);
