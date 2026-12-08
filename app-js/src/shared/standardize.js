/*
 * Molecule standardization and duplicate filtering.
 *
 * Classic script, dual-loaded. RDKit is reached only through an injected
 * `chem` adapter, so the logic here is testable without WebAssembly.
 *
 * Reference: standardizer/mol_standardizer.py, which WISP configures with
 * max_num_atoms=1000, max_num_tautomers=10, include_stereoinfo=False,
 * keep_largest_fragment=True, canonicalize_tautomers=True, normalize=True.
 *
 * What we implement, and why only this much — §7.1 of ROADMAP_JS_PORT.md
 * measured each transform over 1800 molecules from six bundled datasets:
 *
 *   largest fragment + neutralise   implemented (RDKit's ChargeParent)
 *   isotope stripping               implemented
 *   stereo removal                  implemented
 *   Normalizer / Reionizer /        SKIPPED — measured to change nothing at
 *     MetalDisconnector             all once ChargeParent has run
 *   canonical tautomer              NOT implemented — changes 7% of molecules
 *                                   but collapsed zero additional duplicates,
 *                                   and reimplementing RDKit's tautomer
 *                                   enumerator is a project of its own
 *
 * The `chem` adapter:
 *   canonicalize(smiles)        -> string | null
 *   heavyAtomCount(smiles)      -> number | null
 *   smilesToMolblock(smiles)    -> string | null
 *   molblockToSmiles(molblock)  -> string | null
 */
(function (scope) {
    "use strict";

    const WISP = (scope.WISP = scope.WISP || {});

    /** Python's Standardizer(max_num_atoms=1000). */
    const MAX_ATOMS = 1000;

    /**
     * Remove stereochemistry from a SMILES string.
     *
     * "@" only ever appears inside brackets as a chirality marker, and "/" and
     * "\" only ever appear as directional bond markers, so stripping them is
     * safe; re-canonicalising afterwards tidies up the brackets that are left
     * over (e.g. "[CH]" collapses back to "C").
     *
     * @param {string} smiles
     */
    function stripStereoFromSmiles(smiles) {
        return String(smiles || "")
            .replace(/@/g, "")
            .replace(/[/\\]/g, "");
    }

    /**
     * Keep the largest covalent fragment of a dot-separated SMILES.
     * Ties are broken by the longer string, then lexically, so the choice is
     * deterministic rather than input-order dependent.
     *
     * @param {string} smiles
     * @param {(s: string) => number | null} heavyAtomCount
     */
    function largestFragment(smiles, heavyAtomCount) {
        const parts = String(smiles || "").split(".").filter((p) => p !== "");
        if (parts.length <= 1) return parts[0] || null;

        let best = null;
        let bestCount = -1;
        for (const part of parts) {
            const count = heavyAtomCount(part);
            if (count === null || count === undefined) continue;
            if (
                count > bestCount ||
                (count === bestCount &&
                    best !== null &&
                    (part.length > best.length || (part.length === best.length && part < best)))
            ) {
                best = part;
                bestCount = count;
            }
        }
        return best;
    }

    /**
     * Apply the molblock-level transforms: drop isotope labels, neutralise the
     * charges that can be neutralised, and clear drawn stereo.
     *
     * @param {string} molblock
     * @returns {{molblock: string, chargesRemoved: number} | null}
     */
    function cleanMolblock(molblock) {
        const mb = WISP.molblock;
        const parsed = mb.parse(molblock);
        if (!parsed.valid) return null;

        mb.removeIsotopes(parsed);
        mb.clearBondStereo(parsed);
        const { removed } = mb.neutralise(parsed);

        return { molblock: mb.serialize(parsed), chargesRemoved: removed };
    }

    /**
     * Standardize one SMILES.
     *
     * @param {string} smiles
     * @param {any} chem
     * @param {{maxAtoms?: number}} [opts]
     * @returns {{smiles: string | null, error: string | null, changed: boolean}}
     */
    function standardize(smiles, chem, opts) {
        const maxAtoms = (opts && opts.maxAtoms) || MAX_ATOMS;
        const input = String(smiles || "").trim();
        if (!input) return { smiles: null, error: "empty", changed: false };

        // 1. must parse at all
        const canonical = chem.canonicalize(input);
        if (!canonical) return { smiles: null, error: "parse", changed: false };

        // 2. size guard, as TooManyAtomsException did
        const atoms = chem.heavyAtomCount(canonical);
        if (atoms === null) return { smiles: null, error: "parse", changed: false };
        if (atoms >= maxAtoms) return { smiles: null, error: "tooManyAtoms", changed: false };

        // 3. largest fragment
        let working = largestFragment(canonical, (s) => chem.heavyAtomCount(s));
        if (!working) return { smiles: null, error: "noFragment", changed: false };

        // 4. molblock transforms (isotopes, charges, drawn stereo)
        const molblock = chem.smilesToMolblock(working);
        if (molblock) {
            const cleaned = cleanMolblock(molblock);
            if (cleaned) {
                const viaMolblock = chem.molblockToSmiles(cleaned.molblock);
                // Only accept the round trip if it produced a real molecule;
                // otherwise keep the fragment we already had.
                if (viaMolblock) working = viaMolblock;
            }
        }

        // 5. stereo removal at the SMILES level, then re-canonicalise
        const flat = stripStereoFromSmiles(working);
        const final = chem.canonicalize(flat) || chem.canonicalize(working);
        if (!final) return { smiles: null, error: "standardize", changed: false };

        return { smiles: final, error: null, changed: final !== canonical };
    }

    /**
     * Drop rows that share a key but disagree on the target; collapse rows that
     * share a key and agree.
     *
     * Matches `filter_duplicates` in standardizer/mol_standardizer.py:
     *   - a key seen once passes through untouched
     *   - a duplicate group with one distinct target keeps its first row
     *   - a duplicate group with conflicting targets is dropped entirely
     *
     * @param {object[]} rows
     * @param {string} keyField
     * @param {string} targetField
     */
    function filterDuplicates(rows, keyField, targetField) {
        /** @type {Map<string, object[]>} */
        const groups = new Map();
        for (const row of rows) {
            const key = String(row[keyField]);
            const bucket = groups.get(key);
            if (bucket) bucket.push(row);
            else groups.set(key, [row]);
        }

        const kept = [];
        let mergedGroups = 0;
        let droppedConflicting = 0;
        let droppedRows = 0;

        for (const bucket of groups.values()) {
            if (bucket.length === 1) {
                kept.push(bucket[0]);
                continue;
            }
            const distinct = new Set(bucket.map((r) => String(r[targetField])));
            if (distinct.size === 1) {
                kept.push(bucket[0]);
                mergedGroups++;
                droppedRows += bucket.length - 1;
            } else {
                droppedConflicting++;
                droppedRows += bucket.length;
            }
        }

        return {
            rows: kept,
            stats: {
                input: rows.length,
                kept: kept.length,
                mergedGroups,
                droppedConflicting,
                droppedRows,
            },
        };
    }

    WISP.standardize = {
        MAX_ATOMS,
        stripStereoFromSmiles,
        largestFragment,
        cleanMolblock,
        standardize,
        filterDuplicates,
    };
})(self);
