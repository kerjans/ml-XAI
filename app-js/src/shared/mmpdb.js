/*
 * mmpdb.js — matched molecular pair generation, in JavaScript.
 *
 * A port of the parts of mmpdb (https://github.com/rdkit/mmpdb) that WISP
 * uses, targeting **mmpdb 2.1**, which is what WISP/create_MMPs.py shells out
 * to:
 *
 *     mmpdb fragment --num-cuts 1 data.smi -o fragments.fragdb
 *     mmpdb index --max-variable-ratio 0.2 fragments.fragdb -o Index.csv --out csv
 *
 * All the mmpdb algorithms live in this one file. It relies on two things it
 * does not own: `WISP.molblock` as a V2000 codec (RDKit.js exposes no RWMol,
 * so bonds are cut by editing the molblock) and an injected `chem` adapter for
 * everything that needs RDKit itself.
 *
 * ---------------------------------------------------------------------------
 * Scope, and why it is this narrow
 *
 * mmpdb supports 1-3 cuts, chirality-aware "up enumeration", symmetry classes
 * and salt handling. WISP uses `--num-cuts 1`, and standardizes with
 * `include_stereoinfo=False`, so every molecule reaching mmpdb is achiral and
 * every symmetry class is "1".
 *
 * Achiral *input* does not, however, mean achiral *output*: cutting a bond can
 * create a stereocentre that the intact molecule did not have — remove one
 * methyl of an isopropyl group and the carbon it was attached to becomes
 * chiral. mmpdb enumerates both configurations of such centres, so that is
 * implemented here too (see `enumerateUp`). A parity run caught this: assuming
 * it away cost two pairs out of twenty-seven.
 *
 * Multi-cut fragmentation is deliberately NOT implemented. It is not a partial
 * version of single-cut; it needs the symmetry and attachment-order logic that
 * single-cut does not, and nothing in WISP asks for it.
 *
 * ---------------------------------------------------------------------------
 * The chem adapter
 *
 *   canonicalize(smiles)        -> string | null
 *   heavyAtomCount(smiles)      -> number | null
 *   smilesToMolblock(smiles)    -> string | null
 *   molblockToSmiles(molblock)  -> string | null
 *   matchSmarts(smiles, smarts) -> [{atoms: number[]}]
 *   stereoTags(molOrMolblock)   -> [[atomIndex, "(?)" | "(R)" | "(S)"], ...]
 */
(function (scope) {
    "use strict";

    const WISP = (scope.WISP = scope.WISP || {});

    // ---------------------------------------------------------------- config

    /** The named cut-SMARTS aliases from mmpdblib/smarts_aliases.py. */
    const CUT_SMARTS_ALIASES = {
        default: "[#6+0;!$(*=,#[!#6])]!@!=!#[!#0;!#1;!$([CH2]);!$([CH3][CH2])]",
        cut_AlkylChains: "[#6+0;!$(*=,#[!#6])]!@!=!#[!#0;!#1]",
        cut_Amides: "[#6+0]!@!=!#[!#0;!#1;!$([CH2]);!$([CH3][CH2])]",
        cut_all: "[#6+0]!@!=!#[!#0;!#1]",
        exocyclic: "[R]!@!=!#[!#0;!#1]",
        exocyclic_NoMethyl: "[R]!@!=!#[!#0;!#1;!$([CH3])]",
    };

    /** DEFAULT_FRAGMENT_OPTIONS from mmpdblib/config.py, with num_cuts as WISP sets it. */
    const FRAGMENT_DEFAULTS = {
        maxHeavies: 100,
        maxRotatableBonds: 10,
        rotatableSmarts: "[!$([NH]!@C(=O))&!D1&!$(*#*)]-&!@[!$([NH]!@C(=O))&!D1&!$(*#*)]",
        cutSmarts: CUT_SMARTS_ALIASES.default,
        numCuts: 1,
    };

    /** Index options. WISP passes --max-variable-ratio 0.2 and nothing else. */
    const INDEX_DEFAULTS = {
        maxVariableRatio: null,
        minVariableRatio: null,
        maxVariableHeavies: null,
        minVariableHeavies: null,
    };

    /** fragment_algorithm._hydrogen_cut_smiles */
    const HYDROGEN_CUT_SMILES = "[*][H]";

    // ----------------------------------------------------------- molblock ops

    /**
     * Connected components of a parsed molblock, ignoring one bond.
     * @param {any} parsed
     * @param {{a: number, b: number} | null} skipBond 0-based endpoints
     * @returns {number[][]} components as 0-based atom index lists
     */
    function components(parsed, skipBond) {
        const n = parsed.atoms.length;
        /** @type {number[][]} */
        const adj = Array.from({ length: n }, () => []);
        for (const bond of parsed.bonds) {
            const a = bond.a - 1;
            const b = bond.b - 1;
            if (skipBond && ((a === skipBond.a && b === skipBond.b) || (a === skipBond.b && b === skipBond.a))) {
                continue;
            }
            adj[a].push(b);
            adj[b].push(a);
        }

        const seen = new Uint8Array(n);
        const out = [];
        for (let start = 0; start < n; start++) {
            if (seen[start]) continue;
            const stack = [start];
            const group = [];
            seen[start] = 1;
            while (stack.length) {
                const cur = stack.pop();
                group.push(cur);
                for (const next of adj[cur]) {
                    if (!seen[next]) {
                        seen[next] = 1;
                        stack.push(next);
                    }
                }
            }
            group.sort((x, y) => x - y);
            out.push(group);
        }
        return out;
    }

    /**
     * Build a molblock for a subset of atoms, with a dummy atom single-bonded
     * to `attachIndex` — the fragment half of a cut, carrying its attachment
     * point.
     *
     * The dummy inherits the coordinates of the atom that was removed, so the
     * fragment keeps the parent's geometry. That matters: up-enumeration marks
     * chirality with wedge bonds, which RDKit only interprets against 2D
     * coordinates.
     *
     * @param {any} parsed
     * @param {number[]} atomIndices 0-based, within `parsed`
     * @param {number} attachIndex 0-based, must be in atomIndices
     * @param {number} [removedIndex] the atom on the far side of the cut
     * @returns {{molblock: string, remap: Map<number, number>, dummyIndex: number}}
     */
    function buildFragmentParts(parsed, atomIndices, attachIndex, removedIndex) {
        const mb = WISP.molblock;
        const charges = mb.getCharges(parsed);

        /** old 0-based index -> new 0-based index */
        const remap = new Map();
        const atoms = [];
        for (const old of atomIndices) {
            remap.set(old, atoms.length);
            atoms.push(Object.assign({}, parsed.atoms[old]));
        }

        const source =
            removedIndex !== undefined && parsed.atoms[removedIndex]
                ? parsed.atoms[removedIndex]
                : null;
        const dummyIndex = atoms.length;
        atoms.push({
            x: source ? source.x : "    0.0000",
            y: source ? source.y : "    0.0000",
            z: source ? source.z : "    0.0000",
            symbol: "*",
            massDiff: 0,
            chargeCode: 0,
            rest: "",
        });

        const bonds = [];
        for (const bond of parsed.bonds) {
            const a = bond.a - 1;
            const b = bond.b - 1;
            if (!remap.has(a) || !remap.has(b)) continue;
            bonds.push({
                a: remap.get(a) + 1,
                b: remap.get(b) + 1,
                order: bond.order,
                stereo: bond.stereo,
                rest: "",
            });
        }
        bonds.push({ a: remap.get(attachIndex) + 1, b: dummyIndex + 1, order: 1, stereo: 0, rest: "" });

        const fragment = {
            header: ["", "     WISP-JS          2D", ""],
            countsLine: "",
            atoms,
            bonds,
            props: [],
        };

        const kept = new Map();
        for (const [old, charge] of charges) {
            if (remap.has(old)) kept.set(remap.get(old), charge);
        }
        mb.setCharges(fragment, kept);

        return { molblock: mb.serialize(fragment), remap, dummyIndex, parsed: fragment };
    }

    /** @returns {string} just the molblock */
    function buildFragment(parsed, atomIndices, attachIndex, removedIndex) {
        return buildFragmentParts(parsed, atomIndices, attachIndex, removedIndex).molblock;
    }

    /** Attach a dummy atom to one atom without cutting anything (hydrogen cut). */
    function attachDummy(parsed, attachIndex) {
        const all = parsed.atoms.map((_, i) => i);
        return buildFragment(parsed, all, attachIndex);
    }

    /**
     * "Up enumeration": a cut can *create* a stereocentre that the intact
     * molecule did not have — remove one methyl of an isopropyl and the carbon
     * it was attached to becomes chiral. mmpdb enumerates both configurations
     * of any such new centre and indexes them alongside the unspecified form,
     * which is why a single cut can yield three constants rather than one.
     *
     * RDKit.js cannot set a chiral tag directly, so each configuration is
     * produced by marking one bond from the centre as a wedge and then as a
     * hash and letting RDKit perceive the result from the 2D coordinates. We
     * do not care which direction gives which configuration, only that both
     * are generated.
     *
     * @param {any} fragParsed parsed fragment molblock
     * @param {number[]} centres 0-based atom indices within the fragment
     * @param {any} chem
     * @param {string} plainSmiles the fragment's unspecified-stereo SMILES
     * @returns {string[]} distinct chiral SMILES, excluding `plainSmiles`
     */
    function enumerateUp(fragParsed, centres, chem, plainSmiles) {
        const mb = WISP.molblock;
        /** @type {Set<string>} */
        const found = new Set();

        for (const centre of centres) {
            // The wedge has to start at the stereocentre.
            const bondIndex = fragParsed.bonds.findIndex(
                (b) => b.a - 1 === centre || b.b - 1 === centre
            );
            if (bondIndex < 0) continue;

            const bond = fragParsed.bonds[bondIndex];
            const original = { a: bond.a, b: bond.b, stereo: bond.stereo };
            if (bond.a - 1 !== centre) {
                bond.a = original.b;
                bond.b = original.a;
            }

            for (const wedge of [1, 6]) {
                bond.stereo = wedge;
                const smiles = chem.molblockToSmiles(mb.serialize(fragParsed));
                if (smiles && smiles !== plainSmiles) found.add(smiles);
            }

            bond.a = original.a;
            bond.b = original.b;
            bond.stereo = original.stereo;
        }
        return Array.from(found).sort();
    }

    /**
     * Stereocentres that the fragment has and the parent did not.
     * @param {any} chem
     * @param {string} fragMolblock
     * @param {Map<number, number>} remap parent index -> fragment index
     * @param {Set<number>} parentCentres parent atom indices already chiral
     */
    function newStereocentres(chem, fragMolblock, remap, parentCentres) {
        const tags = chem.stereoTags ? chem.stereoTags(fragMolblock) : null;
        if (!tags || !tags.length) return [];

        /** fragment index -> parent index */
        const inverse = new Map();
        for (const [parentIdx, fragIdx] of remap) inverse.set(fragIdx, parentIdx);

        const out = [];
        for (const [fragIdx] of tags) {
            const parentIdx = inverse.get(fragIdx);
            if (parentIdx !== undefined && parentCentres.has(parentIdx)) continue;
            out.push(fragIdx);
        }
        return out;
    }

    // ------------------------------------------------------------- utilities

    /**
     * Rewrite the single dummy atom as the labelled attachment point mmpdb's
     * index output uses: "*CC" -> "[*:1]CC", "[*][H]" -> "[*:1][H]".
     * @param {string} smiles
     */
    function labelAttachment(smiles) {
        if (smiles.indexOf("[*]") >= 0) return smiles.replace("[*]", "[*:1]");
        return smiles.replace("*", "[*:1]");
    }

    /**
     * Normalise a substructure-match result to an array.
     *
     * RDKit.js returns a JSON array of {atoms, bonds} when there are matches
     * but the *object* `{}` when there are none, so a bare `|| []` is not
     * enough and callers that iterate it directly will throw.
     * @param {any} matches
     */
    function asMatches(matches) {
        return Array.isArray(matches) ? matches : [];
    }

    /**
     * The constant with its attachment point replaced by hydrogen, canonical.
     * Port of fragment_algorithm.replace_wildcard_with_H.
     * @param {string} smiles
     * @param {any} chem
     */
    function constantWithH(smiles, chem) {
        let withH;
        if (smiles.indexOf("[*]") >= 0) withH = smiles.replace("[*]", "[H]");
        else if (smiles.indexOf("*") >= 0) withH = smiles.replace("*", "[H]");
        else return null;
        return chem.canonicalize(withH);
    }

    /** Heavy atoms in a fragment SMILES: everything except the dummy and H. */
    function fragmentHeavies(smiles, chem) {
        const count = chem.heavyAtomCount(smiles);
        if (count === null || count === undefined) return null;
        // RDKit counts the dummy atom; mmpdb does not.
        return Math.max(0, count - 1);
    }

    // ----------------------------------------------------------- fragmenting

    /**
     * Fragment one molecule with a single cut.
     *
     * Mirrors make_single_cut: each cuttable bond yields the two halves, and
     * **both** assignments are emitted (half A constant with half B variable,
     * and the reverse). Then the hydrogen fragmentations are added, which is
     * what lets a substituent-to-hydrogen pair like "[*:1]C>>[*:1][H]" exist.
     *
     * @param {string} smiles a canonical, achiral SMILES
     * @param {any} chem
     * @param {object} [options]
     * @returns {{smiles: string, numHeavies: number, fragmentations: object[]} | null}
     */
    function fragmentMolecule(smiles, chem, options) {
        const opts = Object.assign({}, FRAGMENT_DEFAULTS, options || {});

        const canonical = chem.canonicalize(smiles);
        if (!canonical) return null;

        const numHeavies = chem.heavyAtomCount(canonical);
        if (numHeavies === null) return null;
        if (opts.maxHeavies !== null && numHeavies > opts.maxHeavies) return null;

        if (opts.maxRotatableBonds !== null) {
            const rot = asMatches(chem.matchSmarts(canonical, opts.rotatableSmarts));
            if (rot.length > opts.maxRotatableBonds) return null;
        }

        const molblock = chem.smilesToMolblock(canonical);
        if (!molblock) return null;
        const parsed = WISP.molblock.parse(molblock);
        if (!parsed.valid) return null;

        /** @type {object[]} */
        const fragmentations = [];

        /** Stereocentres the intact molecule already had; those are not "new". */
        const parentCentres = new Set();
        if (chem.stereoTags) {
            for (const [idx] of chem.stereoTags(molblock) || []) parentCentres.add(idx);
        }

        // --- cuts on matching bonds
        const matches = asMatches(chem.matchSmarts(canonical, opts.cutSmarts));
        /** @type {Set<string>} */
        const seenBonds = new Set();

        for (const match of matches) {
            if (!match.atoms || match.atoms.length !== 2) continue;
            const [a, b] = match.atoms;
            const key = a < b ? `${a}-${b}` : `${b}-${a}`;
            if (seenBonds.has(key)) continue;
            seenBonds.add(key);

            const parts = components(parsed, { a, b });
            if (parts.length !== 2) continue; // a ring bond; the SMARTS should exclude these

            const first = parts.find((p) => p.indexOf(a) >= 0);
            const second = parts.find((p) => p.indexOf(b) >= 0);
            if (!first || !second) continue;

            const partsA = buildFragmentParts(parsed, first, a, b);
            const partsB = buildFragmentParts(parsed, second, b, a);
            const smilesA = chem.molblockToSmiles(partsA.molblock);
            const smilesB = chem.molblockToSmiles(partsB.molblock);
            if (!smilesA || !smilesB) continue;

            const heaviesA = fragmentHeavies(smilesA, chem);
            const heaviesB = fragmentHeavies(smilesB, chem);
            if (heaviesA === null || heaviesB === null) continue;

            const upA = enumerateUp(
                partsA.parsed,
                newStereocentres(chem, partsA.molblock, partsA.remap, parentCentres),
                chem,
                smilesA
            );
            const upB = enumerateUp(
                partsB.parsed,
                newStereocentres(chem, partsB.molblock, partsB.remap, parentCentres),
                chem,
                smilesB
            );

            // make_single_cut yields both assignments of the two halves, and
            // for each the up-enumerated forms of the constant and variable.
            const emit = (
                variableSmiles, variableHeavies, variableUp,
                constantSmiles, constantHeavies, constantUp
            ) => {
                fragmentations.push({
                    numCuts: 1,
                    variableSmiles,
                    variableHeavies,
                    constantSmiles,
                    constantHeavies,
                    kind: "cut",
                });
                for (const up of constantUp) {
                    fragmentations.push({
                        numCuts: 1,
                        variableSmiles,
                        variableHeavies,
                        constantSmiles: up,
                        constantHeavies,
                        kind: "constant-up",
                    });
                }
                for (const up of variableUp) {
                    fragmentations.push({
                        numCuts: 1,
                        variableSmiles: up,
                        variableHeavies,
                        constantSmiles,
                        constantHeavies,
                        kind: "variable-up",
                    });
                }
            };

            emit(smilesB, heaviesB, upB, smilesA, heaviesA, upA);
            emit(smilesA, heaviesA, upA, smilesB, heaviesB, upB);
        }

        // Each constant also records what it looks like with the attachment
        // point replaced by hydrogen. That is how mmpdb finds hydrogen
        // substitutions at index time: a compound whose whole structure equals
        // some constant's with-H form is the "[*:1][H]" partner for that
        // constant. See replace_wildcard_with_H and index_algorithm.
        for (const fragmentation of fragmentations) {
            fragmentation.constantWithH = constantWithH(fragmentation.constantSmiles, chem);
        }

        return { smiles: canonical, numHeavies, fragmentations };
    }

    /**
     * Fragment many records.
     * @param {{id: string, smiles: string}[]} records
     * @param {any} chem
     * @param {object} [options]
     * @param {(done: number, total: number) => void} [onProgress]
     */
    function fragmentRecords(records, chem, options, onProgress) {
        const out = [];
        records.forEach((record, i) => {
            const result = fragmentMolecule(record.smiles, chem, options);
            if (result) {
                out.push({
                    id: record.id,
                    smiles: result.smiles,
                    numHeavies: result.numHeavies,
                    fragmentations: result.fragmentations,
                });
            }
            if (onProgress && i % 50 === 0) onProgress(i, records.length);
        });
        return out;
    }

    // -------------------------------------------------------------- indexing

    /**
     * Should this fragmentation be indexed?
     * Mirrors the filters in index_algorithm; WISP only sets max_variable_ratio.
     */
    function allowFragment(fragmentation, numHeavies, opts) {
        const v = fragmentation.variableHeavies;
        if (opts.maxVariableHeavies !== null && v > opts.maxVariableHeavies) return false;
        if (opts.minVariableHeavies !== null && v < opts.minVariableHeavies) return false;
        if (!numHeavies) return true;
        const ratio = v / numHeavies;
        if (opts.maxVariableRatio !== null && ratio > opts.maxVariableRatio) return false;
        if (opts.minVariableRatio !== null && ratio < opts.minVariableRatio) return false;
        return true;
    }

    /**
     * Pair up fragmented records that share a constant part.
     *
     * Within a constant group the variables are sorted and every ordered pair
     * of distinct compounds is emitted, which reproduces both the pairing and
     * the row order of `mmpdb index --out csv`.
     *
     * @param {object[]} fragmented output of fragmentRecords
     * @param {object} [options]
     * @returns {object[]} pairs
     */
    function indexFragmentations(fragmented, options) {
        const opts = Object.assign({}, INDEX_DEFAULTS, options || {});

        /** constant smiles -> entries */
        const groups = new Map();
        /** constant smiles -> that constant with H in place of the attachment */
        const withH = new Map();
        /** whole-molecule smiles -> records, for hydrogen substitutions */
        const bySmiles = new Map();

        for (const record of fragmented) {
            let bucket = bySmiles.get(record.smiles);
            if (!bucket) {
                bucket = [];
                bySmiles.set(record.smiles, bucket);
            }
            bucket.push(record);
        }

        for (const record of fragmented) {
            /** guards against one compound contributing the same pair twice */
            const seen = new Set();
            for (const fragmentation of record.fragmentations) {
                if (!allowFragment(fragmentation, record.numHeavies, opts)) continue;

                const key = fragmentation.constantSmiles + "\u0000" + fragmentation.variableSmiles;
                if (seen.has(key)) continue;
                seen.add(key);

                let bucket = groups.get(fragmentation.constantSmiles);
                if (!bucket) {
                    bucket = [];
                    groups.set(fragmentation.constantSmiles, bucket);
                }
                bucket.push({
                    id: record.id,
                    smiles: record.smiles,
                    variable: fragmentation.variableSmiles,
                });
                if (fragmentation.constantWithH && !withH.has(fragmentation.constantSmiles)) {
                    withH.set(fragmentation.constantSmiles, fragmentation.constantWithH);
                }
            }
        }

        // Hydrogen substitutions: any compound that *is* a constant's with-H
        // form joins that constant's group with "[*][H]" as its variable.
        for (const [constant, entries] of groups) {
            const target = withH.get(constant);
            if (!target) continue;
            const partners = bySmiles.get(target);
            if (!partners) continue;

            for (const partner of partners) {
                if (entries.some((e) => e.id === partner.id)) continue;
                if (!allowFragment({ variableHeavies: 0 }, partner.numHeavies, opts)) continue;
                entries.push({
                    id: partner.id,
                    smiles: partner.smiles,
                    variable: HYDROGEN_CUT_SMILES,
                });
            }
        }

        const pairs = [];
        const constants = Array.from(groups.keys()).sort();

        for (const constant of constants) {
            const entries = groups.get(constant);
            if (entries.length < 2) continue;

            entries.sort((x, y) => {
                if (x.variable < y.variable) return -1;
                if (x.variable > y.variable) return 1;
                return x.id < y.id ? -1 : x.id > y.id ? 1 : 0;
            });

            for (let i = 0; i < entries.length; i++) {
                for (let j = i + 1; j < entries.length; j++) {
                    const left = entries[i];
                    const right = entries[j];
                    if (left.id === right.id) continue;
                    if (left.variable === right.variable) continue;
                    pairs.push({
                        smiles1: left.smiles,
                        smiles2: right.smiles,
                        id1: left.id,
                        id2: right.id,
                        transformation:
                            labelAttachment(left.variable) + ">>" + labelAttachment(right.variable),
                        constant: labelAttachment(constant),
                    });
                }
            }
        }
        return pairs;
    }

    /**
     * Fragment and index in one call — the equivalent of the two mmpdb
     * commands WISP runs.
     *
     * @param {{id: string, smiles: string}[]} records
     * @param {any} chem
     * @param {{fragment?: object, index?: object}} [options]
     * @param {(done: number, total: number) => void} [onProgress]
     */
    function run(records, chem, options, onProgress) {
        const opts = options || {};
        const fragmented = fragmentRecords(records, chem, opts.fragment, onProgress);
        return indexFragmentations(fragmented, opts.index);
    }

    /** Render pairs as the headerless TSV that `--out csv` produces. */
    function toTsv(pairs) {
        return pairs
            .map((p) =>
                [p.smiles1, p.smiles2, p.id1, p.id2, p.transformation, p.constant].join("\t")
            )
            .join("\n");
    }

    /**
     * Count atoms in a constant SMARTS, as create_MMPs.count_atoms_in_smarts
     * does, so callers can reproduce the "keep the largest constant" rule.
     * @param {string} constant
     * @param {any} chem
     */
    function constantAtomCount(constant, chem) {
        const count = chem.heavyAtomCount(constant.replace(/\[\*:\d+\]/g, "*"));
        return count === null ? 0 : count;
    }

    /**
     * WISP keeps one pair per (id1, id2): the one with the largest constant,
     * i.e. the smallest transformation. See create_MMP_database.
     * @param {object[]} pairs
     * @param {any} chem
     */
    function keepLargestConstant(pairs, chem) {
        /** @type {Map<string, object>} */
        const best = new Map();
        for (const pair of pairs) {
            const size = constantAtomCount(pair.constant, chem);
            const key = pair.id1 + "\u0000" + pair.id2;
            const current = best.get(key);
            if (!current || size > current.constantAtomCount) {
                best.set(key, Object.assign({}, pair, { constantAtomCount: size }));
            }
        }
        return Array.from(best.values());
    }

    // =======================================================================
    // Atom index resolution
    //
    // Not part of mmpdb: this is WISP's own get_indices.py, which maps a pair's
    // constant part back onto each molecule's atoms so the attribution sums can
    // be split into "variable part" and "constant part". It lives here because
    // it consumes mmpdb output and nothing else does.
    // =======================================================================

    /** Strip the attachment-point labels, leaving a plain SMARTS. */
    function stripAttachmentLabels(constant) {
        return String(constant || "").replace(/\[\*:\d+\]/g, "");
    }

    /**
     * Atoms of `smiles` that are NOT part of `constant` — the variable part.
     *
     * Follows get_unmatched_atom_indices_from_mol: the constant is split on
     * ".", each piece is matched as SMARTS, and when a piece matches in more
     * than one place the match with **exactly one bond to the rest of the
     * molecule** is preferred, since that is the one actually attached at the
     * cut point.
     *
     * Python leaves `best_match` as None when several matches exist and none
     * has exactly one external bond, then crashes on `set.update(None)`. Here
     * that case falls back to the first match, and `ambiguous` reports it.
     *
     * @param {string} smiles
     * @param {string} constant with or without [*:n] labels
     * @param {any} chem
     * @returns {{variable: number[], constant: number[], ambiguous: boolean, matched: boolean}}
     */
    function resolveAtomIndices(smiles, constant, chem) {
        const empty = { variable: [], constant: [], ambiguous: false, matched: false };

        const molblock = chem.smilesToMolblock(smiles);
        if (!molblock) return empty;
        const parsed = WISP.molblock.parse(molblock);
        if (!parsed.valid) return empty;

        const total = parsed.atoms.length;
        const pieces = stripAttachmentLabels(constant)
            .split(".")
            .map((p) => p.trim())
            .filter((p) => p !== "");
        if (!pieces.length) return empty;

        /** @type {Set<number>} */
        const matchedAtoms = new Set();
        let ambiguous = false;
        let anyMatched = false;

        for (const piece of pieces) {
            const matches = asMatches(chem.matchSmarts(smiles, piece));
            if (!matches.length) continue;
            anyMatched = true;

            let chosen = matches[0].atoms;
            if (matches.length >= 2) {
                let preferred = null;
                for (const match of matches) {
                    const inMatch = new Set(match.atoms);
                    let external = 0;
                    for (const atom of match.atoms) {
                        for (const nb of WISP.molblock.neighbourIndices(parsed, atom)) {
                            if (!inMatch.has(nb)) external++;
                        }
                    }
                    if (external === 1) {
                        preferred = match.atoms;
                        break;
                    }
                }
                if (preferred) chosen = preferred;
                else ambiguous = true; // Python would raise here
            }
            for (const atom of chosen) matchedAtoms.add(atom);
        }

        const variable = [];
        const constantIdx = [];
        for (let i = 0; i < total; i++) {
            if (matchedAtoms.has(i)) constantIdx.push(i);
            else variable.push(i);
        }
        return { variable, constant: constantIdx, ambiguous, matched: anyMatched };
    }

    /**
     * Resolve both members of a pair at once.
     * Port of get_unmatched_atom_indices_fragments.
     */
    function resolvePairIndices(smiles1, smiles2, constant, chem) {
        return {
            first: resolveAtomIndices(smiles1, constant, chem),
            second: resolveAtomIndices(smiles2, constant, chem),
        };
    }

    /**
     * Expand an index set by one bond, as get_neighbors does — used by the
     * paper-reproduction locality analysis.
     * @param {string} smiles
     * @param {number[]} indices
     * @param {any} chem
     */
    function withNeighbours(smiles, indices, chem) {
        const molblock = chem.smilesToMolblock(smiles);
        if (!molblock) return indices.slice();
        const parsed = WISP.molblock.parse(molblock);
        if (!parsed.valid) return indices.slice();

        const base = new Set(indices);
        const out = new Set(indices);
        for (const index of indices) {
            for (const nb of WISP.molblock.neighbourIndices(parsed, index)) {
                if (!base.has(nb)) out.add(nb);
            }
        }
        return Array.from(out).sort((a, b) => a - b);
    }

    WISP.mmpdb = {
        CUT_SMARTS_ALIASES,
        FRAGMENT_DEFAULTS,
        INDEX_DEFAULTS,
        HYDROGEN_CUT_SMILES,
        components,
        buildFragment,
        buildFragmentParts,
        enumerateUp,
        newStereocentres,
        attachDummy,
        labelAttachment,
        asMatches,
        fragmentHeavies,
        fragmentMolecule,
        fragmentRecords,
        allowFragment,
        indexFragmentations,
        run,
        toTsv,
        constantAtomCount,
        keepLargestConstant,
        stripAttachmentLabels,
        resolveAtomIndices,
        resolvePairIndices,
        withNeighbours,
    };
})(self);
