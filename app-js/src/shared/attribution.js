/*
 * attribution.js — the mutation-based atom attributor, WISP's primary
 * explainability method.
 *
 * Classic script, dual-loaded. RDKit is reached only through an injected
 * `chem` adapter and the model only through an injected `predict`, so the
 * logic here is testable without either.
 *
 * Port of WISP/atom_attributor_vec.py. The idea is simple and model-agnostic:
 * replace one atom with a different element, ask the model again, and take the
 * drop in prediction as that atom's contribution.
 *
 *   for each atom i:
 *       for each element e != element(i):
 *           build the mutant; skip it if it will not sanitise
 *   predict the originals and every mutant in one batch
 *   attribution[i] = mean(y_original - y_mutant) over atom i's valid mutants
 *
 * Atoms with no valid mutant keep an attribution of 0, as in Python.
 *
 * Two notes on the implementation:
 *
 * - RDKit.js has no RWMol, so each mutant is produced by rewriting the element
 *   symbol in the molblock and re-parsing. An invalid mutation comes back as
 *   null, which is exactly the signal Python gets from its try/except.
 * - This is the most expensive stage in WISP: roughly `heavy_atoms * 11`
 *   predictions, which for a 1100-molecule set is around 58,000. Mutants are
 *   deduplicated before featurisation, because the same fragment-level change
 *   recurs constantly across a dataset.
 */
(function (scope) {
    "use strict";

    const WISP = (scope.WISP = scope.WISP || {});

    /** ORGANIC_ATOM_SYMBOLS from atom_attributor_vec.py — the RDKit organic subset. */
    const ORGANIC_ATOM_SYMBOLS = [
        "H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Br", "I",
    ];

    /** Python processes molecules in chunks of 256. */
    const CHUNK_SIZE = 256;

    /**
     * Every single-atom mutation of one molecule that still parses.
     *
     * @param {string} smiles
     * @param {any} chem adapter with smilesToMolblock / molblockToSmiles
     * @param {string[]} [symbols]
     * @returns {{atomIndex: number, from: string, to: string, smiles: string}[]}
     */
    function mutateAtoms(smiles, chem, symbols) {
        const elements = symbols || ORGANIC_ATOM_SYMBOLS;
        const molblock = chem.smilesToMolblock(smiles);
        if (!molblock) return [];

        const parsed = WISP.molblock.parse(molblock);
        if (!parsed.valid) return [];

        const out = [];
        for (let atomIndex = 0; atomIndex < parsed.atoms.length; atomIndex++) {
            const original = WISP.molblock.getAtomSymbol(parsed, atomIndex);
            if (!original) continue;

            for (const element of elements) {
                if (element === original) continue;

                WISP.molblock.setAtomSymbol(parsed, atomIndex, element);
                const mutated = chem.molblockToSmiles(WISP.molblock.serialize(parsed));
                if (mutated) {
                    out.push({ atomIndex, from: original, to: element, smiles: mutated });
                }
            }
            // put the atom back before moving on
            WISP.molblock.setAtomSymbol(parsed, atomIndex, original);
        }
        return out;
    }

    /**
     * Attribute one chunk of molecules.
     *
     * @param {{smiles: string, atoms: number}[]} molecules
     * @param {any} chem
     * @param {(smilesList: string[]) => Map<string, number>} predict
     * @param {string[]} [symbols]
     * @returns {Float64Array[]} one attribution array per molecule
     */
    function attributeChunk(molecules, chem, predict, symbols) {
        /** @type {Array<{atomIndex: number, smiles: string}[]>} */
        const perMolecule = [];
        const needed = new Set();

        for (const molecule of molecules) {
            const mutations = mutateAtoms(molecule.smiles, chem, symbols);
            perMolecule.push(mutations);
            needed.add(molecule.smiles);
            for (const mutation of mutations) needed.add(mutation.smiles);
        }

        const predictions = predict(Array.from(needed));

        return molecules.map((molecule, index) => {
            const attributions = new Float64Array(molecule.atoms);
            const original = predictions.get(molecule.smiles);
            if (original === undefined || !Number.isFinite(original)) return attributions;

            /** atom index -> running sum and count of prediction drops */
            const sums = new Float64Array(molecule.atoms);
            const counts = new Int32Array(molecule.atoms);

            for (const mutation of perMolecule[index]) {
                if (mutation.atomIndex >= molecule.atoms) continue;
                const mutant = predictions.get(mutation.smiles);
                if (mutant === undefined || !Number.isFinite(mutant)) continue;
                sums[mutation.atomIndex] += original - mutant;
                counts[mutation.atomIndex] += 1;
            }

            for (let i = 0; i < molecule.atoms; i++) {
                attributions[i] = counts[i] ? sums[i] / counts[i] : 0;
            }
            return attributions;
        });
    }

    /**
     * Attribute every molecule, in chunks.
     *
     * @param {{smiles: string, atoms: number}[]} molecules
     * @param {any} chem
     * @param {(smilesList: string[]) => Map<string, number>} predict
     * @param {{chunkSize?: number, symbols?: string[],
     *          onProgress?: (done: number, total: number) => void}} [opts]
     * @returns {Float64Array[]}
     */
    function attributeMolecules(molecules, chem, predict, opts) {
        const options = opts || {};
        const chunkSize = options.chunkSize || CHUNK_SIZE;
        /** @type {Float64Array[]} */
        const out = [];

        for (let start = 0; start < molecules.length; start += chunkSize) {
            const chunk = molecules.slice(start, start + chunkSize);
            out.push(...attributeChunk(chunk, chem, predict, options.symbols));
            if (options.onProgress) options.onProgress(Math.min(start + chunkSize, molecules.length), molecules.length);
        }
        return out;
    }

    /**
     * Divide every attribution by the standard deviation of all of them,
     * pooled across the dataset.
     *
     * Port of normalize_atom_attributions. A single global scalar is the point:
     * it keeps one colour scale comparable across every molecule, which is what
     * makes the heatmap gallery readable side by side.
     *
     * @param {Float64Array[]} attributions modified in place
     * @returns {{attributions: Float64Array[], std: number}}
     */
    function normalizeByGlobalStd(attributions) {
        let count = 0;
        let total = 0;
        for (const row of attributions) {
            for (const value of row) {
                if (Number.isFinite(value)) {
                    total += value;
                    count++;
                }
            }
        }
        if (!count) return { attributions, std: 0 };

        const mean = total / count;
        let variance = 0;
        for (const row of attributions) {
            for (const value of row) {
                if (Number.isFinite(value)) variance += (value - mean) * (value - mean);
            }
        }
        // numpy's nanstd is the population standard deviation.
        const std = Math.sqrt(variance / count);
        if (!(std > 0)) return { attributions, std: 0 };

        for (const row of attributions) {
            for (let i = 0; i < row.length; i++) row[i] /= std;
        }
        return { attributions, std };
    }

    WISP.attribution = {
        ORGANIC_ATOM_SYMBOLS,
        CHUNK_SIZE,
        mutateAtoms,
        attributeChunk,
        attributeMolecules,
        normalizeByGlobalStd,
    };
})(self);
