/*
 * descriptors.js — RDKit's `Descriptors.descList` in JavaScript.
 *
 * Classic script, dual-loaded. Needs `WISP.descriptorData` (generated from the
 * installed RDKit by app-js/tests/fixtures/make_descriptor_data.py) and a
 * `chem` adapter for RDKit itself.
 *
 * ---------------------------------------------------------------------------
 * Why this file exists
 *
 * RDKit.js exposes 43 descriptors through `get_descriptors()`. Python's
 * `Descriptors.descList` has 217. That gap is not a WebAssembly limitation:
 * descList is assembled in *Python*, with the fr_* counts coming from SMARTS
 * queries in Fragments.py and the VSA families, EState indices and several
 * others implemented as Python on top of the C++ primitives. So no build of
 * the C++ library exposes them, and the only way to close the gap is to port
 * the Python.
 *
 * Measuring the port against Python showed the gap costs real accuracy: the
 * Python model leans on MolLogP, BertzCT, MaxAbsPartialCharge and the VSA
 * families, and we had almost none of them.
 *
 * ---------------------------------------------------------------------------
 * What is implemented, and what is not
 *
 *   fr_* (85)            SMARTS counts, straight from FragmentDescriptors.csv
 *   SlogP_VSA (12)       Crippen logP per atom, binned by Labute surface area
 *   SMR_VSA (10)         Crippen MR per atom, same binning
 *   EState_VSA (11)      EState index per atom, binned by surface area
 *   VSA_EState (10)      surface area per atom, binned by EState index
 *   EState extremes (4)  Max/Min/MaxAbs/MinAbs EState index
 *   weights, counts      MolWt, HeavyAtomMolWt, ExactMolWt, NumValenceElectrons,
 *                        NumRadicalElectrons, NOCount, NHOHCount, Chi0, Chi1
 *
 * NOT implemented, and why:
 *
 *   BCUT2D (8)           needs eigenvalues of a Burden matrix *and* Gasteiger
 *                        charges; two hard pieces for eight descriptors
 *   PEOE_VSA (14)        needs Gasteiger charges, whose parameter table is
 *   partial charges (4)  compiled into RDKit's C++ and is not in any data file
 *                        we can extract, so it would have to be retyped from
 *                        the literature and silently trusted
 *   Ipc, AvgIpc, SPS,    one-off formulas with poor effort-to-value
 *   qed, FpDensity (7)
 *
 * Everything implemented here is checked value-by-value against RDKit in
 * app-js/tests/descriptor-parity.html. Anything that does not match is listed
 * there rather than quietly shipped.
 */
(function (scope) {
    "use strict";

    const WISP = (scope.WISP = scope.WISP || {});

    /** RDKit.js names -> descList names, for the 43 we get natively. */
    const NATIVE_ALIASES = {
        CrippenClogP: "MolLogP",
        CrippenMR: "MolMR",
        exactmw: "ExactMolWt",
        amw: "MolWt",
        NumHeavyAtoms: "HeavyAtomCount",
        tpsa: "TPSA",
        labuteASA: "LabuteASA",
        NumRotatableBonds: "NumRotatableBonds",
        FractionCSP3: "FractionCSP3",
        NumRings: "RingCount",
        NumAromaticRings: "NumAromaticRings",
        NumAliphaticRings: "NumAliphaticRings",
        NumSaturatedRings: "NumSaturatedRings",
        NumHeterocycles: "NumHeterocycles",
        NumAromaticHeterocycles: "NumAromaticHeterocycles",
        NumAliphaticHeterocycles: "NumAliphaticHeterocycles",
        NumSaturatedHeterocycles: "NumSaturatedHeterocycles",
        NumHBD: "NumHDonors",
        NumHBA: "NumHAcceptors",
        NumHeteroatoms: "NumHeteroatoms",
        NumSpiroAtoms: "NumSpiroAtoms",
        NumBridgeheadAtoms: "NumBridgeheadAtoms",
        NumAtomStereoCenters: "NumAtomStereoCenters",
        NumUnspecifiedAtomStereoCenters: "NumUnspecifiedAtomStereoCenters",
        hallKierAlpha: "HallKierAlpha",
        kappa1: "Kappa1",
        kappa2: "Kappa2",
        kappa3: "Kappa3",
        chi0n: "Chi0n",
        chi1n: "Chi1n",
        chi2n: "Chi2n",
        chi3n: "Chi3n",
        chi4n: "Chi4n",
        chi0v: "Chi0v",
        chi1v: "Chi1v",
        chi2v: "Chi2v",
        chi3v: "Chi3v",
        chi4v: "Chi4v",
        Phi: "Phi",
    };

    // ----------------------------------------------------------------- graph

    /**
     * A plain molecular graph from RDKit.js's `get_json()` (CommonChem).
     * The `rdkitRepresentation` extension carries aromaticity and ring
     * perception, so nothing has to be re-derived.
     */
    function buildGraph(doc) {
        const mol = doc && doc.molecules && doc.molecules[0];
        if (!mol) return null;

        const atomDefaults = (doc.defaults && doc.defaults.atom) || {};
        const bondDefaults = (doc.defaults && doc.defaults.bond) || {};
        const pick = (obj, key, defaults, fallback) =>
            obj[key] !== undefined ? obj[key] : defaults[key] !== undefined ? defaults[key] : fallback;

        const n = mol.atoms.length;
        const z = new Int32Array(n);
        const chg = new Int32Array(n);
        const impHs = new Int32Array(n);
        const nRad = new Int32Array(n);

        mol.atoms.forEach((atom, i) => {
            z[i] = pick(atom, "z", atomDefaults, 6);
            chg[i] = pick(atom, "chg", atomDefaults, 0);
            impHs[i] = pick(atom, "impHs", atomDefaults, 0);
            nRad[i] = pick(atom, "nRad", atomDefaults, 0);
        });

        const bonds = mol.bonds.map((bond) => ({
            a: bond.atoms[0],
            b: bond.atoms[1],
            bo: pick(bond, "bo", bondDefaults, 1),
            aromatic: false,
        }));

        const ext = (mol.extensions || []).find((e) => e.name === "rdkitRepresentation") || {};
        const aromaticAtom = new Uint8Array(n);
        for (const i of ext.aromaticAtoms || []) aromaticAtom[i] = 1;
        for (const i of ext.aromaticBonds || []) if (bonds[i]) bonds[i].aromatic = true;

        /** @type {number[][]} */
        const adj = Array.from({ length: n }, () => []);
        for (const bond of bonds) {
            adj[bond.a].push(bond.b);
            adj[bond.b].push(bond.a);
        }

        return { n, z, chg, impHs, nRad, bonds, adj, aromaticAtom, rings: ext.atomRings || [] };
    }

    /** Topological distance matrix by breadth-first search. */
    function distanceMatrix(graph) {
        const { n, adj } = graph;
        const dist = [];
        for (let start = 0; start < n; start++) {
            const row = new Int32Array(n).fill(-1);
            row[start] = 0;
            const queue = [start];
            for (let head = 0; head < queue.length; head++) {
                const cur = queue[head];
                for (const next of adj[cur]) {
                    if (row[next] < 0) {
                        row[next] = row[cur] + 1;
                        queue.push(next);
                    }
                }
            }
            dist.push(row);
        }
        return dist;
    }

    /** Principal quantum number, as GetPrincipleQuantumNumber defines it. */
    function principalQuantumNumber(z) {
        if (z <= 2) return 1;
        if (z <= 10) return 2;
        if (z <= 18) return 3;
        if (z <= 36) return 4;
        if (z <= 54) return 5;
        if (z <= 86) return 6;
        return 7;
    }

    // ------------------------------------------------------------- Labute ASA

    /**
     * Per-atom approximate surface area. Port of `_pyLabuteHelper`.
     *
     * The returned array has n+1 entries: index 0 is the hydrogen bucket and
     * atom i is at index i+1, which is the offset every VSA family indexes by.
     */
    function labuteContribs(graph, includeHs) {
        const data = WISP.descriptorData;
        const radiusOf = (z) => {
            const r = data.elements.rb0[z];
            return r === undefined ? 1.5 : r;
        };

        const n = graph.n;
        const Vi = new Float64Array(n + 1);
        const rads = new Float64Array(n + 1);
        rads[0] = radiusOf(1);
        for (let i = 0; i < n; i++) rads[i + 1] = radiusOf(graph.z[i]);

        for (const bond of graph.bonds) {
            const i = bond.a + 1;
            const j = bond.b + 1;
            const Ri = rads[i];
            const Rj = rads[j];
            const scale = bond.aromatic
                ? data.bondScaleFacts[0]
                : data.bondScaleFacts[bond.bo] !== undefined
                ? data.bondScaleFacts[bond.bo]
                : 0;
            const bij = Ri + Rj - scale;
            const dij = Math.min(Math.max(Math.abs(Ri - Rj), bij), Ri + Rj);
            // Python reads `Rj*Rj - (Ri - dij)**2 / dij`, so only the squared
            // term is divided. Bracketing the whole expression is wrong.
            Vi[i] += Rj * Rj - ((Ri - dij) * (Ri - dij)) / dij;
            Vi[j] += Ri * Ri - ((Rj - dij) * (Rj - dij)) / dij;
        }

        if (includeHs !== false) {
            // One hydrogen interaction *per atom*, not per implicit hydrogen —
            // the reference loops over atoms, not over H counts.
            const Rj = rads[0];
            for (let i = 1; i <= n; i++) {
                const Ri = rads[i];
                const dij = Ri + Rj; // bij == Ri + Rj here, so the clamp is a no-op
                Vi[i] += Rj * Rj - ((Ri - dij) * (Ri - dij)) / dij;
                Vi[0] += Ri * Ri - ((Rj - dij) * (Rj - dij)) / dij;
            }
        }

        for (let i = 0; i <= n; i++) {
            const Ri = rads[i];
            Vi[i] = 4 * Math.PI * Ri * Ri - Math.PI * Ri * Vi[i];
        }
        return Vi;
    }

    // --------------------------------------------------------------- EState

    /** Port of EState.EStateIndices. */
    function eStateIndices(graph) {
        const data = WISP.descriptorData;
        const n = graph.n;
        const Is = new Float64Array(n);

        for (let i = 0; i < n; i++) {
            const degree = graph.adj[i].length;
            if (!degree) continue;
            const z = graph.z[i];
            const outer = data.elements.nOuterElecs[z];
            if (outer === undefined) continue;
            const dv = outer - graph.impHs[i];
            const N = principalQuantumNumber(z);
            Is[i] = ((4 / (N * N)) * dv + 1) / degree;
        }

        const dist = distanceMatrix(graph);
        const accum = new Float64Array(n);
        for (let i = 0; i < n; i++) {
            for (let j = i + 1; j < n; j++) {
                const d = dist[i][j];
                if (d < 0) continue; // disconnected
                const p = d + 1;
                const tmp = (Is[i] - Is[j]) / (p * p);
                accum[i] += tmp;
                accum[j] -= tmp;
            }
        }

        const out = new Float64Array(n);
        for (let i = 0; i < n; i++) out[i] = accum[i] + Is[i];
        return out;
    }

    // ------------------------------------------------- Chi connectivity

    /**
     * Kier-Hall deltas.
     *
     * `n` ("simple") deltas are `nOuterElecs - nHs` for every element.
     * `v` ("valence") deltas apply the second-row correction
     * `(nOuterElecs - nHs) / (Z - nOuterElecs - 1)`, which is `_hkDeltas`.
     *
     * Worked example, CC(C)Cl: n-deltas [1, 3, 1, 7] and v-deltas
     * [1, 3, 1, 0.7778], which reproduce RDKit's Chi0n 2.9553 and
     * Chi0v 3.7112.
     */
    function kierDeltas(graph, valence) {
        const data = WISP.descriptorData;
        const out = new Float64Array(graph.n);
        for (let i = 0; i < graph.n; i++) {
            const z = graph.z[i];
            const nV = data.elements.nOuterElecs[z];
            if (nV === undefined) continue;
            const simple = nV - graph.impHs[i];
            if (valence && z > 10) {
                const denom = z - nV - 1;
                out[i] = denom > 0 ? simple / denom : simple;
            } else {
                out[i] = simple;
            }
        }
        return out;
    }

    /**
     * Chi connectivity index of a given order: the sum over every simple path
     * of `order` bonds of 1 / sqrt(product of deltas along the path).
     *
     * Implemented here rather than taken from RDKit.js because **RDKit.js's
     * `chi2n` and `chi2v` return 0 for almost every molecule**, which the
     * descriptor parity run caught. The other orders agree, which is what
     * makes this implementation checkable: orders 0, 1, 3 and 4 are verified
     * against RDKit.js's own values and order 2 against Python.
     */
    function chiN(graph, deltas, order) {
        if (order === 0) {
            let total = 0;
            for (let i = 0; i < graph.n; i++) {
                if (deltas[i] > 0) total += 1 / Math.sqrt(deltas[i]);
            }
            return total;
        }

        let total = 0;
        const seen = new Set();
        const visited = new Uint8Array(graph.n);
        /** Bond keys along the current walk; also the path's identity. */
        const used = [];

        const bondKey = (a, b) => (a < b ? a + "_" + b : b + "_" + a);

        /**
         * A path is identified by its *set of bonds*, which makes both
         * directions and every starting point the same path.
         */
        const record = (product) => {
            const key = used.slice().sort().join("|");
            if (seen.has(key)) return;
            seen.add(key);
            if (product > 0) total += 1 / Math.sqrt(product);
        };

        const walk = (current, depth, product, start) => {
            if (depth === order) {
                record(product);
                return;
            }
            for (const next of graph.adj[current]) {
                const key = bondKey(current, next);
                if (used.indexOf(key) >= 0) continue; // never reuse a bond

                if (visited[next]) {
                    // A walk may close onto an atom it already passed through,
                    // which is how rings contribute, and the atom need not be
                    // the start: RDKit counts (3,4,5,6,4) for a phenyl epoxide.
                    // Only ever valid as the final step.
                    //
                    // The two cases weigh differently. Closing onto the START
                    // makes the walk a ring, and the shared atom is counted
                    // once — cyclopropane's Chi3n is 1/sqrt(2*2*2), not
                    // 1/sqrt(2^4). Closing onto an interior atom is not a ring
                    // traversal and that atom is counted twice.
                    if (depth + 1 !== order) continue;
                    used.push(key);
                    record(next === start ? product : product * deltas[next]);
                    used.pop();
                    continue;
                }

                visited[next] = 1;
                used.push(key);
                walk(next, depth + 1, product * deltas[next], start);
                used.pop();
                visited[next] = 0;
            }
        };

        for (let i = 0; i < graph.n; i++) {
            visited[i] = 1;
            walk(i, 0, deltas[i], i);
            visited[i] = 0;
        }
        return total;
    }

    // -------------------------------------------------------------- Crippen

    /**
     * Per-atom (logP, MR). Port of `_pyGetAtomContribs`: patterns are tried in
     * order and the first one to claim an atom as its *first* match atom wins.
     */
    /*
     * Known limitation. Python calls `GetSubstructMatches(patt, False, False)`
     * — uniquify off — so a symmetric pattern reports every orientation and
     * each end can be claimed. RDKit.js's `get_substruct_matches` takes no
     * options and always uniquifies, so for a pattern like `[CX2]#[A;!#1]` on
     * an alkyne only one of the two carbons is offered as a match's first
     * atom; the other falls through to the generic `[#6]` type.
     *
     * Measured cost: 2 of 178 descriptors (SMR_VSA7 and SMR_VSA9) differ on 1
     * of 128 molecules. Left as-is rather than worked around, because every
     * workaround involves guessing at SMARTS semantics we cannot see.
     */
    function crippenContribs(graph, input, chem) {
        const patterns = WISP.descriptorData.crippen;
        const n = graph.n;
        const logp = new Float64Array(n);
        const mr = new Float64Array(n);
        const done = new Uint8Array(n);
        let found = 0;

        for (const [smarts, patLogp, patMr] of patterns) {
            if (found >= n) break;
            const matches = chem.matchSmarts(input, smarts);
            if (!matches || !matches.length) continue;
            for (const match of matches) {
                const first = match.atoms && match.atoms[0];
                if (first === undefined || done[first]) continue;
                done[first] = 1;
                logp[first] = patLogp;
                mr[first] = patMr;
                found++;
                if (found >= n) break;
            }
        }
        return { logp, mr };
    }

    // ----------------------------------------------------------------- bins

    /** bisect_right: index of the first bin strictly greater than value. */
    function bisectRight(bins, value) {
        let low = 0;
        let high = bins.length;
        while (low < high) {
            const mid = (low + high) >> 1;
            if (value < bins[mid]) high = mid;
            else low = mid + 1;
        }
        return low;
    }

    /**
     * Accumulate `weights[i]` into the bin chosen by `values[i]`.
     * @returns {Float64Array} length bins.length + 1
     */
    function binnedSum(bins, values, weights) {
        const out = new Float64Array(bins.length + 1);
        for (let i = 0; i < values.length; i++) {
            out[bisectRight(bins, values[i])] += weights[i];
        }
        return out;
    }

    // ----------------------------------------------------------- descriptors

    /**
     * Compute every implemented descriptor.
     *
     * @param {string} input SMILES or molblock
     * @param {any} chem adapter: molJson(input), matchSmarts(input, smarts)
     * @param {{native?: Record<string, number>}} [opts] RDKit.js's own
     *        get_descriptors output, merged in under its descList names
     * @returns {Record<string, number> | null}
     */
    function compute(input, chem, opts) {
        const doc = chem.molJson(input);
        const graph = buildGraph(doc);
        if (!graph) return null;

        const data = WISP.descriptorData;
        /** @type {Record<string, number>} */
        const out = {};

        // --- whatever RDKit.js gives us natively, under its descList name
        const native = (opts && opts.native) || null;
        if (native) {
            for (const [from, to] of Object.entries(NATIVE_ALIASES)) {
                if (native[from] !== undefined) out[to] = native[from];
            }
        }

        // --- weights and simple counts
        let molWt = 0;
        let heavyWt = 0;
        let exactWt = 0;
        let valence = 0;
        let radicals = 0;
        let nO = 0;
        let nN = 0;
        let nhoh = 0;

        const hMass = data.elements.weight[1];
        const hExact = data.elements.exactMass[1];

        for (let i = 0; i < graph.n; i++) {
            const z = graph.z[i];
            const w = data.elements.weight[z] || 0;
            const e = data.elements.exactMass[z] || 0;
            const hs = graph.impHs[i];

            molWt += w + hs * hMass;
            heavyWt += w;
            exactWt += e + hs * hExact;
            valence += (data.elements.nOuterElecs[z] || 0) + hs - graph.chg[i];
            radicals += graph.nRad[i];

            if (z === 8) {
                nO++;
                if (hs > 0) nhoh += hs;
            }
            if (z === 7) {
                nN++;
                if (hs > 0) nhoh += hs;
            }
        }

        out.MolWt = molWt;
        out.HeavyAtomMolWt = heavyWt;
        if (out.ExactMolWt === undefined) out.ExactMolWt = exactWt;
        out.NumValenceElectrons = valence;
        out.NumRadicalElectrons = radicals;
        out.NOCount = nO + nN;
        out.NHOHCount = nhoh;

        // --- simple connectivity indices
        let chi0 = 0;
        let chi1 = 0;
        for (let i = 0; i < graph.n; i++) {
            const d = graph.adj[i].length;
            if (d > 0) chi0 += 1 / Math.sqrt(d);
        }
        for (const bond of graph.bonds) {
            const da = graph.adj[bond.a].length;
            const db = graph.adj[bond.b].length;
            if (da > 0 && db > 0) chi1 += 1 / Math.sqrt(da * db);
        }
        out.Chi0 = chi0;
        out.Chi1 = chi1;

        // --- Chi connectivity, orders 0-4, both delta flavours.
        // These overwrite RDKit.js's values on purpose: its chi2n and chi2v
        // are wrong (see chiN), and computing the whole family one way keeps
        // them consistent with each other.
        const deltaN = kierDeltas(graph, false);
        const deltaV = kierDeltas(graph, true);
        for (let order = 0; order <= 4; order++) {
            out["Chi" + order + "n"] = chiN(graph, deltaN, order);
            out["Chi" + order + "v"] = chiN(graph, deltaV, order);
        }

        // --- fragment counts
        for (const [name, smarts] of data.fragments) {
            const matches = chem.matchSmarts(input, smarts);
            out[name] = matches ? matches.length : 0;
        }

        // --- surface-area based families
        const vol = labuteContribs(graph, true);
        const atomVol = new Float64Array(graph.n);
        for (let i = 0; i < graph.n; i++) atomVol[i] = vol[i + 1];

        const crippen = crippenContribs(graph, input, chem);
        const slogp = binnedSum(data.bins.slogp, crippen.logp, atomVol);
        for (let i = 0; i < slogp.length; i++) out["SlogP_VSA" + (i + 1)] = slogp[i];

        const smr = binnedSum(data.bins.smr, crippen.mr, atomVol);
        for (let i = 0; i < smr.length; i++) out["SMR_VSA" + (i + 1)] = smr[i];

        const estate = eStateIndices(graph);
        const estateVsa = binnedSum(data.bins.estate, estate, atomVol);
        for (let i = 0; i < estateVsa.length; i++) out["EState_VSA" + (i + 1)] = estateVsa[i];

        const vsaEstate = binnedSum(data.bins.vsaEState, atomVol, estate);
        for (let i = 0; i < vsaEstate.length; i++) out["VSA_EState" + (i + 1)] = vsaEstate[i];

        // --- Gasteiger charges: PEOE_VSA and the partial-charge extremes
        if (WISP.gasteiger) {
            const q = WISP.gasteiger.charges(graph);
            const peoe = binnedSum(data.bins.peoe, q, atomVol);
            for (let i = 0; i < peoe.length; i++) out["PEOE_VSA" + (i + 1)] = peoe[i];

            if (q.length) {
                let max = -Infinity;
                let min = Infinity;
                for (const value of q) {
                    if (!Number.isFinite(value)) continue;
                    if (value > max) max = value;
                    if (value < min) min = value;
                }
                if (Number.isFinite(max) && Number.isFinite(min)) {
                    out.MaxPartialCharge = max;
                    out.MinPartialCharge = min;
                    out.MaxAbsPartialCharge = Math.max(Math.abs(max), Math.abs(min));
                    out.MinAbsPartialCharge = Math.min(Math.abs(max), Math.abs(min));
                }
            }
        }

        if (estate.length) {
            let max = -Infinity;
            let min = Infinity;
            let maxAbs = -Infinity;
            let minAbs = Infinity;
            for (const value of estate) {
                if (value > max) max = value;
                if (value < min) min = value;
                const abs = Math.abs(value);
                if (abs > maxAbs) maxAbs = abs;
                if (abs < minAbs) minAbs = abs;
            }
            out.MaxEStateIndex = max;
            out.MinEStateIndex = min;
            out.MaxAbsEStateIndex = maxAbs;
            out.MinAbsEStateIndex = minAbs;
        }

        return out;
    }

    /** Every descriptor name this module can produce, sorted. */
    function names() {
        const data = WISP.descriptorData;
        const out = new Set(Object.values(NATIVE_ALIASES));
        for (const [name] of data.fragments) out.add(name);
        for (let i = 1; i <= data.bins.slogp.length + 1; i++) out.add("SlogP_VSA" + i);
        for (let i = 1; i <= data.bins.smr.length + 1; i++) out.add("SMR_VSA" + i);
        for (let i = 1; i <= data.bins.estate.length + 1; i++) out.add("EState_VSA" + i);
        for (let i = 1; i <= data.bins.vsaEState.length + 1; i++) out.add("VSA_EState" + i);
        if (WISP.gasteiger) {
            for (let i = 1; i <= data.bins.peoe.length + 1; i++) out.add("PEOE_VSA" + i);
            for (const n of [
                "MaxPartialCharge", "MinPartialCharge",
                "MaxAbsPartialCharge", "MinAbsPartialCharge",
            ]) out.add(n);
        }
        for (const n of [
            "MolWt", "HeavyAtomMolWt", "ExactMolWt", "NumValenceElectrons",
            "NumRadicalElectrons", "NOCount", "NHOHCount", "Chi0", "Chi1",
            "MaxEStateIndex", "MinEStateIndex", "MaxAbsEStateIndex", "MinAbsEStateIndex",
        ]) out.add(n);
        return Array.from(out).sort();
    }

    WISP.descriptors = {
        NATIVE_ALIASES,
        buildGraph,
        distanceMatrix,
        principalQuantumNumber,
        labuteContribs,
        kierDeltas,
        chiN,
        eStateIndices,
        crippenContribs,
        bisectRight,
        binnedSum,
        compute,
        names,
    };
})(self);
