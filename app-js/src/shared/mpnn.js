/**
 * A directed message-passing neural network, as chemprop builds one.
 *
 * Port of the model `WISP/chemprop.py` constructs — chemprop 2.2.0 with every
 * default left alone:
 *
 *     mp  = nn.BondMessagePassing()      d_h 300, depth 3, ReLU, no dropout
 *     agg = nn.MeanAggregation()
 *     ffn = nn.RegressionFFN()           300 -> 300 -> 1
 *     MPNN(mp, agg, ffn, batch_norm=True, [MAE])
 *
 * Shapes were read out of the installed package rather than recalled:
 * `W_i` is 300x86 without bias, `W_h` 300x300 without bias, `W_o` 300x372
 * with bias, atom features are 72 wide and bond features 14.
 *
 * ## What it computes
 *
 * Messages live on directed bonds, not atoms — the "D" in D-MPNN. For a bond
 * u->v the message gathers everything flowing into u *except* what came back
 * from v, which is what stops a message immediately echoing along the bond it
 * arrived on:
 *
 *     h⁰(u→v) = ReLU(W_i · [f_atom(u) ‖ f_bond(uv)])
 *     m(u→v)  = Σ_{k→u, k≠v} h(k→u)
 *     h(u→v)  = ReLU(h⁰(u→v) + W_h · m(u→v))          (depth − 1 times)
 *     h(v)    = ReLU(W_o · [f_atom(v) ‖ Σ_{k→v} h(k→v)] + b_o)
 *
 * then mean over atoms, batch norm, and a two-layer head.
 *
 * ## Gradients
 *
 * Written out by hand. There is no autograd here and this file is not a
 * framework: the architecture is fixed, so the backward pass is just the
 * forward pass read upwards. That is a deliberate trade — a general tape
 * would be more code and slower, and nothing else in the app needs one.
 *
 * ## Where it cannot match chemprop
 *
 * Two atom features are not recoverable from RDKit.js and are inferred:
 * hybridization (RDKit.js exposes none; `gasteiger.js` already perceives it
 * from steric number, and that routine is reused) and nothing else — mass and
 * aromaticity come straight from the element table and the molecule JSON.
 * Trained weights will therefore differ from a chemprop run even with the
 * same seed, because the optimiser sees slightly different inputs for atoms
 * whose hybridization is perceived differently, and because PyTorch's RNG
 * cannot be reproduced here at all.
 *
 * What *is* checkable, and is checked in tests/mpnn-parity.html: given the
 * same weights and the same molecule, the forward pass agrees with chemprop
 * to single-precision. That pins the architecture exactly and leaves only the
 * initialisation and the data order as sources of difference.
 */
(function (global) {
    "use strict";

    const WISP = global.WISP || (global.WISP = {});

    // ---------------------------------------------------- featurisation

    /** chemprop's MultiHotAtomFeaturizer.v2 choice lists, in order. */
    const ATOMIC_NUMS = [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20,
        21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 53,
    ];
    const DEGREES = [0, 1, 2, 3, 4, 5];
    const FORMAL_CHARGES = [-1, -2, 1, 2, 0];
    const CHIRAL_TAGS = [0, 1, 2, 3];
    const NUM_HS = [0, 1, 2, 3, 4];
    /** RDKit HybridizationType order as chemprop lists it. */
    const HYBRIDIZATIONS = ["S", "SP", "SP2", "SP2D", "SP3", "SP3D", "SP3D2"];

    /** Each block is its choices plus one slot for "not in the list". */
    const ATOM_FDIM =
        ATOMIC_NUMS.length + 1 +
        DEGREES.length + 1 +
        FORMAL_CHARGES.length + 1 +
        CHIRAL_TAGS.length + 1 +
        NUM_HS.length + 1 +
        HYBRIDIZATIONS.length + 1 +
        2; // aromatic, mass/100
    const BOND_FDIM = 14;

    /**
     * One atom's feature vector, written into `out` at `off`.
     *
     * Mirrors MultiHotAtomFeaturizer.__call__: for each property, set the bit
     * for its value, or the block's last bit when the value is not in the
     * list; then the aromatic flag and a hundredth of the atomic mass.
     */
    function writeAtomFeatures(out, off, atom) {
        let i = off;
        const block = (choices, value) => {
            const j = choices.indexOf(value);
            out[i + (j < 0 ? choices.length : j)] = 1;
            i += choices.length + 1;
        };
        block(ATOMIC_NUMS, atom.z);
        block(DEGREES, atom.totalDegree);
        block(FORMAL_CHARGES, atom.charge);
        block(CHIRAL_TAGS, atom.chiralTag);
        block(NUM_HS, atom.totalNumHs);
        block(HYBRIDIZATIONS, atom.hybridization);
        out[i] = atom.aromatic ? 1 : 0;
        out[i + 1] = 0.01 * atom.mass;
    }

    /**
     * One bond's feature vector.
     *
     * Follows MultiHotBondFeaturizer.__call__ literally, including its layout:
     * slot 0 marks a null bond, 1–4 the bond type, 5 conjugated, 6 in-ring,
     * 7–13 the stereo one-hot.
     *
     * The bond-type block writes at `1 + index` and then advances by only 4,
     * so an unrecognised type would land on slot 5 and be overwritten by the
     * conjugation flag a moment later. That is chemprop's behaviour, not a
     * transcription slip; it cannot bite for the four types it lists.
     */
    function writeBondFeatures(out, off, bond) {
        if (!bond) {
            out[off] = 1;
            return;
        }
        let i = off + 1;
        const types = [1, 2, 3, 4]; // single, double, triple, aromatic
        const t = types.indexOf(bond.order);
        if (t >= 0) out[i + t] = 1;
        i += 4;
        out[i] = bond.conjugated ? 1 : 0;
        out[i + 1] = bond.inRing ? 1 : 0;
        i += 2;
        const stereo = bond.stereo >= 0 && bond.stereo <= 5 ? bond.stereo : 6;
        out[i + stereo] = 1;
    }

    /**
     * Turn one molecule into the directed-graph form the network consumes.
     *
     * Every bond becomes two directed edges, and `rev` pairs them so the
     * message step can subtract the one it came from.
     *
     * @param {any} mol {atoms, bonds} as described by WISP.mpnn.readMolecule
     * @returns {any} {nAtoms, nEdges, V, E, src, dst, rev}
     */
    function molGraph(mol) {
        const nAtoms = mol.atoms.length;
        const nEdges = mol.bonds.length * 2;

        const V = new Float32Array(nAtoms * ATOM_FDIM);
        for (let a = 0; a < nAtoms; a++) writeAtomFeatures(V, a * ATOM_FDIM, mol.atoms[a]);

        const E = new Float32Array(nEdges * BOND_FDIM);
        const src = new Int32Array(nEdges);
        const dst = new Int32Array(nEdges);
        const rev = new Int32Array(nEdges);

        let e = 0;
        for (const bond of mol.bonds) {
            writeBondFeatures(E, e * BOND_FDIM, bond);
            src[e] = bond.a;
            dst[e] = bond.b;
            writeBondFeatures(E, (e + 1) * BOND_FDIM, bond);
            src[e + 1] = bond.b;
            dst[e + 1] = bond.a;
            rev[e] = e + 1;
            rev[e + 1] = e;
            e += 2;
        }
        return { nAtoms, nEdges, V, E, src, dst, rev };
    }

    /**
     * Concatenate graphs into one, as chemprop's BatchMolGraph does, with an
     * atom->molecule map so the mean aggregation knows where each graph ends.
     */
    function batchGraphs(graphs) {
        let nAtoms = 0;
        let nEdges = 0;
        for (const g of graphs) {
            nAtoms += g.nAtoms;
            nEdges += g.nEdges;
        }

        const V = new Float32Array(nAtoms * ATOM_FDIM);
        const E = new Float32Array(nEdges * BOND_FDIM);
        const src = new Int32Array(nEdges);
        const dst = new Int32Array(nEdges);
        const rev = new Int32Array(nEdges);
        const owner = new Int32Array(nAtoms);
        const sizes = new Int32Array(graphs.length);

        let aOff = 0;
        let eOff = 0;
        graphs.forEach((g, m) => {
            V.set(g.V, aOff * ATOM_FDIM);
            E.set(g.E, eOff * BOND_FDIM);
            for (let i = 0; i < g.nEdges; i++) {
                src[eOff + i] = g.src[i] + aOff;
                dst[eOff + i] = g.dst[i] + aOff;
                rev[eOff + i] = g.rev[i] + eOff;
            }
            for (let i = 0; i < g.nAtoms; i++) owner[aOff + i] = m;
            sizes[m] = g.nAtoms;
            aOff += g.nAtoms;
            eOff += g.nEdges;
        });

        return { nMols: graphs.length, nAtoms, nEdges, V, E, src, dst, rev, owner, sizes };
    }

    /**
     * Read RDKit.js's molecule JSON into the shape the featuriser wants.
     *
     * Three of chemprop's inputs are not in that JSON and have to be worked
     * out here. Each is measured against RDKit in tests/mpnn-parity.html
     * rather than assumed:
     *
     *   hybridization  RDKit.js exposes none. Derived from the steric number,
     *                  the same quantity RDKit's own AssignHybridization uses.
     *   conjugation    Derived from the rule RDKit applies: a bond between two
     *                  atoms that each have a multiple bond or an available
     *                  lone pair.
     *   ring membership  Derived from the `atomRings` the JSON does carry.
     *
     * @param {any} doc parsed get_json() output
     * @returns {any} {atoms, bonds} or null
     */
    function readMolecule(doc) {
        const mol = doc && doc.molecules && doc.molecules[0];
        if (!mol) return null;
        const defaults = (doc.defaults && doc.defaults.atom) || {};
        const bondDefaults = (doc.defaults && doc.defaults.bond) || {};
        const ext = (mol.extensions || []).find((e) => e.name === "rdkitRepresentation") || {};
        const aromaticAtoms = new Set(ext.aromaticAtoms || []);
        const aromaticBonds = new Set((ext.aromaticBonds || []).map(Number));
        const elements = WISP.descriptorData.elements;

        const n = mol.atoms.length;
        const atoms = mol.atoms.map((a) => ({
            z: a.z === undefined ? defaults.z : a.z,
            charge: a.chg === undefined ? defaults.chg || 0 : a.chg,
            impHs: a.impHs === undefined ? defaults.impHs || 0 : a.impHs,
            chiralTag: chiralTagOf(a.stereo === undefined ? defaults.stereo : a.stereo),
            aromatic: false,
            heavyDegree: 0,
            explicitHs: 0,
            bondOrderSum: 0,
            hasMultiple: false,
        }));
        for (const i of aromaticAtoms) if (atoms[i]) atoms[i].aromatic = true;

        // Ring membership per bond, from the atom rings the JSON provides.
        const ringPairs = new Set();
        for (const ring of ext.atomRings || []) {
            for (let k = 0; k < ring.length; k++) {
                const a = ring[k];
                const b = ring[(k + 1) % ring.length];
                ringPairs.add(a < b ? a + "," + b : b + "," + a);
            }
        }

        const bonds = [];
        mol.bonds.forEach((b, index) => {
            const a0 = b.atoms[0];
            const a1 = b.atoms[1];
            const aromatic = aromaticBonds.has(index);
            const bo = b.bo === undefined ? bondDefaults.bo || 1 : b.bo;
            const order = aromatic ? 4 : bo;
            const weight = aromatic ? 1.5 : bo;

            atoms[a0].bondOrderSum += weight;
            atoms[a1].bondOrderSum += weight;
            if (atoms[a0].z === 1) atoms[a1].explicitHs++;
            else atoms[a0].heavyDegree++;
            if (atoms[a1].z === 1) atoms[a0].explicitHs++;
            else atoms[a1].heavyDegree++;
            if (bo > 1 || aromatic) {
                atoms[a0].hasMultiple = true;
                atoms[a1].hasMultiple = true;
            }

            bonds.push({
                a: a0,
                b: a1,
                order,
                aromatic,
                inRing: ringPairs.has(a0 < a1 ? a0 + "," + a1 : a1 + "," + a0),
                stereo: stereoOf(b.stereo === undefined ? bondDefaults.stereo : b.stereo),
                conjugated: false,
            });
        });

        // Degree counts every neighbour, hydrogens included; RDKit's
        // GetTotalDegree and GetTotalNumHs both fold implicit Hs back in.
        for (let i = 0; i < n; i++) {
            const a = atoms[i];
            const sigma = a.heavyDegree + a.explicitHs + a.impHs;
            a.totalDegree = sigma;
            a.totalNumHs = a.impHs + a.explicitHs;
            a.mass = elements.weight[String(a.z)] || 0;
            // Each implicit hydrogen is a bond, and contributes one to the
            // order sum. Leaving them out inflates the lone-pair count and
            // turned every methyl carbon into SP3D.
            a.bondOrderSum += a.impHs;
            a.lonePairs = lonePairsOf(a, elements);
            a.hybridization = hybridizationOf(a, sigma);
        }

        promoteConjugated(atoms, bonds);

        for (const bond of bonds) {
            const x = atoms[bond.a];
            const y = atoms[bond.b];
            const able = (at) => at.hasMultiple || at.lonePairs > 0;
            bond.conjugated = bond.aromatic || (able(x) && able(y) && (x.hasMultiple || y.hasMultiple));
        }

        return { atoms, bonds };
    }

    /** RDKit's ChiralType as an integer, from the JSON's spelling. */
    function chiralTagOf(stereo) {
        if (stereo === "cw") return 1;
        if (stereo === "ccw") return 2;
        if (stereo === "other") return 3;
        return 0;
    }

    /** RDKit's BondStereo as an integer. */
    function stereoOf(stereo) {
        switch (stereo) {
            case "cis": return 3;
            case "trans": return 4;
            case "either": return 1;
            case "z": return 2;
            case "e": return 5;
            default: return 0;
        }
    }

    /** Electrons left over after bonding, in pairs. */
    function lonePairsOf(atom, elements) {
        const outer = elements.nOuterElecs[String(atom.z)];
        if (outer === undefined) return 0;
        const used = atom.bondOrderSum + atom.charge;
        return Math.max(0, Math.floor((outer - used) / 2 + 1e-9));
    }

    /**
     * Hybridization from the steric number, which is what RDKit does: count
     * sigma bonds and lone pairs, and read the answer off that total.
     */
    function hybridizationOf(atom, sigma) {
        if (atom.z === 1) return "S";
        const orbitals = sigma + atom.lonePairs;
        if (orbitals <= 1) return "S";
        if (orbitals === 2) return "SP";
        if (orbitals === 3) return "SP2";
        if (orbitals === 4) return "SP3";
        if (orbitals === 5) return "SP3D";
        return "SP3D2";
    }

    /**
     * Promote a lone-pair atom from SP3 to SP2 where it is conjugated.
     *
     * Sterics alone call the ester and acid oxygens of aspirin SP3; RDKit
     * calls them SP2, because each sits next to a carbonyl or an aromatic
     * ring. Only a carbon or aromatic neighbour promotes — conjugation with a
     * hypervalent centre does not, so the thioether sulfur of a thiophosphate
     * and the nitrogen of a sulfonamide stay SP3. This is the same rule
     * gasteiger.js arrived at, where getting it wrong was visible in the
     * partial charges.
     */
    function promoteConjugated(atoms, bonds) {
        const pi = atoms.map(() => false);
        const adjacency = atoms.map(() => []);
        for (const bond of bonds) {
            adjacency[bond.a].push(bond.b);
            adjacency[bond.b].push(bond.a);
            if (bond.aromatic || bond.order >= 2) {
                pi[bond.a] = true;
                pi[bond.b] = true;
            }
        }
        atoms.forEach((atom, i) => {
            if (atom.hybridization !== "SP3" || atom.lonePairs <= 0) return;
            for (const j of adjacency[i]) {
                const other = atoms[j];
                if (other.aromatic || (other.z === 6 && pi[j])) {
                    atom.hybridization = "SP2";
                    return;
                }
            }
        });
    }

    // ------------------------------------------------------ linear algebra

    /**
     * C(m×n) = A(m×k) · Bᵀ, with B stored n×k row-major.
     *
     * Weights are kept out×in, matching torch's Linear, so both operands are
     * read along contiguous rows in the inner loop.
     */
    function gemmNT(A, m, k, B, n, C) {
        for (let i = 0; i < m; i++) {
            const ai = i * k;
            const ci = i * n;
            for (let j = 0; j < n; j++) {
                const bj = j * k;
                let s = 0;
                for (let l = 0; l < k; l++) s += A[ai + l] * B[bj + l];
                C[ci + j] = s;
            }
        }
    }

    /** dW(n×k) += dCᵀ(n×m) · A(m×k) */
    function accumulateWeightGrad(dC, m, n, A, k, dW) {
        for (let i = 0; i < m; i++) {
            const ci = i * n;
            const ai = i * k;
            for (let j = 0; j < n; j++) {
                const g = dC[ci + j];
                if (g === 0) continue;
                const wj = j * k;
                for (let l = 0; l < k; l++) dW[wj + l] += g * A[ai + l];
            }
        }
    }

    /** dA(m×k) = dC(m×n) · B(n×k) */
    function inputGrad(dC, m, n, B, k, dA) {
        dA.fill(0);
        for (let i = 0; i < m; i++) {
            const ci = i * n;
            const ai = i * k;
            for (let j = 0; j < n; j++) {
                const g = dC[ci + j];
                if (g === 0) continue;
                const bj = j * k;
                for (let l = 0; l < k; l++) dA[ai + l] += g * B[bj + l];
            }
        }
    }

    // ------------------------------------------------------------- model

    const DEFAULTS = {
        hidden: 300,
        depth: 3,
        ffnHidden: 300,
        epochs: 50,
        batchSize: 64,
        initLr: 1e-4,
        maxLr: 1e-3,
        finalLr: 1e-4,
        warmupEpochs: 2,
        batchNorm: true,
        seed: 6,
        valFraction: 0.2,
    };

    /** torch's nn.Linear default: U(-1/√fan_in, +1/√fan_in) for weight and bias. */
    function initLinear(out, inDim, rng) {
        const bound = 1 / Math.sqrt(inDim);
        const w = new Float32Array(out * inDim);
        for (let i = 0; i < w.length; i++) w[i] = (rng() * 2 - 1) * bound;
        return w;
    }

    class MPNN {
        /** @param {Partial<typeof DEFAULTS>} [options] */
        constructor(options) {
            const o = Object.assign({}, DEFAULTS, options || {});
            this.opts = o;
            const rng = WISP.ingest.mulberry32(o.seed);
            const h = o.hidden;

            this.W_i = initLinear(h, ATOM_FDIM + BOND_FDIM, rng);
            this.W_h = initLinear(h, h, rng);
            this.W_o = initLinear(h, ATOM_FDIM + h, rng);
            this.b_o = initLinear(h, ATOM_FDIM + h, rng).subarray(0, h).slice();

            this.W1 = initLinear(o.ffnHidden, h, rng);
            this.b1 = new Float32Array(o.ffnHidden);
            this.W2 = initLinear(1, o.ffnHidden, rng);
            this.b2 = new Float32Array(1);

            // BatchNorm1d(h): learned scale and shift, plus running statistics
            // used at inference, exactly as torch keeps them.
            this.bnGamma = new Float32Array(h).fill(1);
            this.bnBeta = new Float32Array(h);
            this.bnMean = new Float32Array(h);
            this.bnVar = new Float32Array(h).fill(1);
            this.bnMomentum = 0.1;
            this.bnEps = 1e-5;

            this.targetMean = 0;
            this.targetStd = 1;
            this.trained = false;
        }

        /** Every learnable tensor, in a fixed order, for the optimiser. */
        parameters() {
            return [
                this.W_i, this.W_h, this.W_o, this.b_o,
                this.W1, this.b1, this.W2, this.b2,
                this.bnGamma, this.bnBeta,
            ];
        }

        /**
         * Forward pass over a batch.
         *
         * @param {any} bmg batched graph
         * @param {boolean} training batch norm uses batch statistics when true
         * @returns {any} predictions plus everything the backward pass needs
         */
        forward(bmg, training) {
            const h = this.opts.hidden;
            const { nAtoms, nEdges, V, E, src, dst, rev } = bmg;
            const xDim = ATOM_FDIM + BOND_FDIM;

            // --- edge inputs: [f_atom(src) ‖ f_bond]
            const X = new Float32Array(nEdges * xDim);
            for (let e = 0; e < nEdges; e++) {
                X.set(V.subarray(src[e] * ATOM_FDIM, (src[e] + 1) * ATOM_FDIM), e * xDim);
                X.set(E.subarray(e * BOND_FDIM, (e + 1) * BOND_FDIM), e * xDim + ATOM_FDIM);
            }

            const H0 = new Float32Array(nEdges * h);
            gemmNT(X, nEdges, xDim, this.W_i, h, H0);

            /** H after each activation, kept for the backward pass. */
            const Hs = [];
            let H = new Float32Array(nEdges * h);
            for (let i = 0; i < H.length; i++) H[i] = H0[i] > 0 ? H0[i] : 0;
            Hs.push(H);

            const Ms = [];
            for (let step = 1; step < this.opts.depth; step++) {
                // A[v] = Σ over edges arriving at v
                const A = new Float32Array(nAtoms * h);
                for (let e = 0; e < nEdges; e++) {
                    const ao = dst[e] * h;
                    const eo = e * h;
                    for (let c = 0; c < h; c++) A[ao + c] += H[eo + c];
                }
                // m(u→v) = A[u] − h(v→u)
                const M = new Float32Array(nEdges * h);
                for (let e = 0; e < nEdges; e++) {
                    const ao = src[e] * h;
                    const eo = e * h;
                    const ro = rev[e] * h;
                    for (let c = 0; c < h; c++) M[eo + c] = A[ao + c] - H[ro + c];
                }
                Ms.push(M);

                const WH = new Float32Array(nEdges * h);
                gemmNT(M, nEdges, h, this.W_h, h, WH);
                const next = new Float32Array(nEdges * h);
                for (let i = 0; i < next.length; i++) {
                    const z = H0[i] + WH[i];
                    next[i] = z > 0 ? z : 0;
                }
                H = next;
                Hs.push(H);
            }

            // --- atom readout
            const Mfin = new Float32Array(nAtoms * h);
            for (let e = 0; e < nEdges; e++) {
                const ao = dst[e] * h;
                const eo = e * h;
                for (let c = 0; c < h; c++) Mfin[ao + c] += H[eo + c];
            }

            const yDim = ATOM_FDIM + h;
            const Y = new Float32Array(nAtoms * yDim);
            for (let a = 0; a < nAtoms; a++) {
                Y.set(V.subarray(a * ATOM_FDIM, (a + 1) * ATOM_FDIM), a * yDim);
                Y.set(Mfin.subarray(a * h, (a + 1) * h), a * yDim + ATOM_FDIM);
            }
            const P = new Float32Array(nAtoms * h);
            gemmNT(Y, nAtoms, yDim, this.W_o, h, P);
            const Hv = new Float32Array(nAtoms * h);
            for (let a = 0; a < nAtoms; a++) {
                for (let c = 0; c < h; c++) {
                    const z = P[a * h + c] + this.b_o[c];
                    P[a * h + c] = z;
                    Hv[a * h + c] = z > 0 ? z : 0;
                }
            }

            // --- mean over the atoms of each molecule
            const G = new Float32Array(bmg.nMols * h);
            for (let a = 0; a < nAtoms; a++) {
                const mo = bmg.owner[a] * h;
                const ao = a * h;
                for (let c = 0; c < h; c++) G[mo + c] += Hv[ao + c];
            }
            for (let m = 0; m < bmg.nMols; m++) {
                const n = bmg.sizes[m] || 1;
                for (let c = 0; c < h; c++) G[m * h + c] /= n;
            }

            // --- batch norm
            let BN = G;
            let bnCache = null;
            if (this.opts.batchNorm) {
                BN = new Float32Array(bmg.nMols * h);
                const mean = new Float32Array(h);
                const invStd = new Float32Array(h);
                if (training && bmg.nMols > 1) {
                    const varr = new Float32Array(h);
                    for (let m = 0; m < bmg.nMols; m++)
                        for (let c = 0; c < h; c++) mean[c] += G[m * h + c];
                    for (let c = 0; c < h; c++) mean[c] /= bmg.nMols;
                    for (let m = 0; m < bmg.nMols; m++)
                        for (let c = 0; c < h; c++) {
                            const d = G[m * h + c] - mean[c];
                            varr[c] += d * d;
                        }
                    for (let c = 0; c < h; c++) varr[c] /= bmg.nMols;
                    for (let c = 0; c < h; c++) invStd[c] = 1 / Math.sqrt(varr[c] + this.bnEps);
                    // torch tracks the unbiased variance in its running stats.
                    const correction = bmg.nMols / Math.max(1, bmg.nMols - 1);
                    for (let c = 0; c < h; c++) {
                        this.bnMean[c] = (1 - this.bnMomentum) * this.bnMean[c] + this.bnMomentum * mean[c];
                        this.bnVar[c] =
                            (1 - this.bnMomentum) * this.bnVar[c] +
                            this.bnMomentum * varr[c] * correction;
                    }
                    bnCache = { mean, invStd, varr };
                } else {
                    for (let c = 0; c < h; c++) {
                        mean[c] = this.bnMean[c];
                        invStd[c] = 1 / Math.sqrt(this.bnVar[c] + this.bnEps);
                    }
                }
                for (let m = 0; m < bmg.nMols; m++)
                    for (let c = 0; c < h; c++) {
                        const xhat = (G[m * h + c] - mean[c]) * invStd[c];
                        BN[m * h + c] = xhat * this.bnGamma[c] + this.bnBeta[c];
                    }
            }

            // --- head
            const nf = this.opts.ffnHidden;
            const F1 = new Float32Array(bmg.nMols * nf);
            gemmNT(BN, bmg.nMols, h, this.W1, nf, F1);
            const A1 = new Float32Array(bmg.nMols * nf);
            for (let m = 0; m < bmg.nMols; m++)
                for (let c = 0; c < nf; c++) {
                    const z = F1[m * nf + c] + this.b1[c];
                    F1[m * nf + c] = z;
                    A1[m * nf + c] = z > 0 ? z : 0;
                }
            const OUT = new Float32Array(bmg.nMols);
            for (let m = 0; m < bmg.nMols; m++) {
                let s = this.b2[0];
                for (let c = 0; c < nf; c++) s += A1[m * nf + c] * this.W2[c];
                OUT[m] = s;
            }

            return { bmg, X, H0, Hs, Ms, Mfin, Y, P, Hv, G, BN, bnCache, F1, A1, OUT };
        }

        /**
         * Gradients of the mean squared error, accumulated into `grads`.
         * Returns the loss.
         */
        backward(cache, targets, grads) {
            const h = this.opts.hidden;
            const nf = this.opts.ffnHidden;
            const { bmg, X, H0, Hs, Ms, Y, P, G, BN, bnCache, F1, A1, OUT } = cache;
            const n = bmg.nMols;
            const [dW_i, dW_h, dW_o, db_o, dW1, db1, dW2, db2, dGamma, dBeta] = grads;

            // --- loss
            let loss = 0;
            const dOut = new Float32Array(n);
            for (let m = 0; m < n; m++) {
                const diff = OUT[m] - targets[m];
                loss += diff * diff;
                dOut[m] = (2 * diff) / n;
            }
            loss /= n;

            // --- head
            const dA1 = new Float32Array(n * nf);
            for (let m = 0; m < n; m++) {
                db2[0] += dOut[m];
                for (let c = 0; c < nf; c++) {
                    dW2[c] += dOut[m] * A1[m * nf + c];
                    dA1[m * nf + c] = dOut[m] * this.W2[c];
                }
            }
            const dF1 = new Float32Array(n * nf);
            for (let i = 0; i < dF1.length; i++) dF1[i] = F1[i] > 0 ? dA1[i] : 0;
            for (let m = 0; m < n; m++) for (let c = 0; c < nf; c++) db1[c] += dF1[m * nf + c];
            accumulateWeightGrad(dF1, n, nf, BN, h, dW1);
            const dBN = new Float32Array(n * h);
            inputGrad(dF1, n, nf, this.W1, h, dBN);

            // --- batch norm
            let dG = dBN;
            if (this.opts.batchNorm) {
                dG = new Float32Array(n * h);
                if (bnCache) {
                    const { mean, invStd } = bnCache;
                    for (let c = 0; c < h; c++) {
                        let sumDy = 0;
                        let sumDyXhat = 0;
                        for (let m = 0; m < n; m++) {
                            const xhat = (G[m * h + c] - mean[c]) * invStd[c];
                            const dy = dBN[m * h + c];
                            sumDy += dy;
                            sumDyXhat += dy * xhat;
                            dGamma[c] += dy * xhat;
                            dBeta[c] += dy;
                        }
                        for (let m = 0; m < n; m++) {
                            const xhat = (G[m * h + c] - mean[c]) * invStd[c];
                            dG[m * h + c] =
                                (this.bnGamma[c] * invStd[c] * (n * dBN[m * h + c] - sumDy - xhat * sumDyXhat)) / n;
                        }
                    }
                } else {
                    for (let c = 0; c < h; c++) {
                        const invStd = 1 / Math.sqrt(this.bnVar[c] + this.bnEps);
                        for (let m = 0; m < n; m++) dG[m * h + c] = dBN[m * h + c] * this.bnGamma[c] * invStd;
                    }
                }
            }

            // --- mean aggregation
            const dHv = new Float32Array(bmg.nAtoms * h);
            for (let a = 0; a < bmg.nAtoms; a++) {
                const m = bmg.owner[a];
                const scale = 1 / (bmg.sizes[m] || 1);
                for (let c = 0; c < h; c++) dHv[a * h + c] = dG[m * h + c] * scale;
            }

            // --- atom readout
            const dP = new Float32Array(bmg.nAtoms * h);
            for (let i = 0; i < dP.length; i++) dP[i] = P[i] > 0 ? dHv[i] : 0;
            for (let a = 0; a < bmg.nAtoms; a++) for (let c = 0; c < h; c++) db_o[c] += dP[a * h + c];
            const yDim = ATOM_FDIM + h;
            accumulateWeightGrad(dP, bmg.nAtoms, h, Y, yDim, dW_o);
            const dY = new Float32Array(bmg.nAtoms * yDim);
            inputGrad(dP, bmg.nAtoms, h, this.W_o, yDim, dY);

            // only the message half of [V ‖ M] has upstream gradient
            const dMfin = new Float32Array(bmg.nAtoms * h);
            for (let a = 0; a < bmg.nAtoms; a++)
                for (let c = 0; c < h; c++) dMfin[a * h + c] = dY[a * yDim + ATOM_FDIM + c];

            let dH = new Float32Array(bmg.nEdges * h);
            for (let e = 0; e < bmg.nEdges; e++) {
                const ao = bmg.dst[e] * h;
                const eo = e * h;
                for (let c = 0; c < h; c++) dH[eo + c] = dMfin[ao + c];
            }

            // --- message passing, unrolled backwards
            const dH0 = new Float32Array(bmg.nEdges * h);
            for (let step = this.opts.depth - 1; step >= 1; step--) {
                const Hprev = Hs[step - 1];
                const Hcur = Hs[step];
                const M = Ms[step - 1];

                const dZ = new Float32Array(bmg.nEdges * h);
                for (let i = 0; i < dZ.length; i++) dZ[i] = Hcur[i] > 0 ? dH[i] : 0;
                // z = H0 + W_h·m, so H0 picks up the gradient directly
                for (let i = 0; i < dZ.length; i++) dH0[i] += dZ[i];

                accumulateWeightGrad(dZ, bmg.nEdges, h, M, h, dW_h);
                const dM = new Float32Array(bmg.nEdges * h);
                inputGrad(dZ, bmg.nEdges, h, this.W_h, h, dM);

                // m(u→v) = A[u] − h(v→u)
                const dA = new Float32Array(bmg.nAtoms * h);
                for (let e = 0; e < bmg.nEdges; e++) {
                    const ao = bmg.src[e] * h;
                    const eo = e * h;
                    for (let c = 0; c < h; c++) dA[ao + c] += dM[eo + c];
                }
                const dPrev = new Float32Array(bmg.nEdges * h);
                for (let e = 0; e < bmg.nEdges; e++) {
                    const ao = bmg.dst[e] * h;
                    const eo = e * h;
                    for (let c = 0; c < h; c++) dPrev[eo + c] += dA[ao + c];
                }
                for (let e = 0; e < bmg.nEdges; e++) {
                    const ro = bmg.rev[e] * h;
                    const eo = e * h;
                    for (let c = 0; c < h; c++) dPrev[ro + c] -= dM[eo + c];
                }
                dH = dPrev;
                void Hprev;
            }

            // h(0) = ReLU(H0)
            for (let i = 0; i < dH.length; i++) if (H0[i] > 0) dH0[i] += dH[i];
            accumulateWeightGrad(dH0, bmg.nEdges, h, X, ATOM_FDIM + BOND_FDIM, dW_i);

            return loss;
        }

        /** Predictions in the original target units. */
        predictGraphs(graphs) {
            const out = new Float64Array(graphs.length);
            const size = Math.max(1, this.opts.batchSize);
            for (let i = 0; i < graphs.length; i += size) {
                const slice = graphs.slice(i, i + size);
                const cache = this.forward(batchGraphs(slice), false);
                for (let m = 0; m < slice.length; m++) {
                    out[i + m] = cache.OUT[m] * this.targetStd + this.targetMean;
                }
            }
            return out;
        }
    }

    // ---------------------------------------------------------- training

    /** chemprop's Noam-like schedule: linear warmup, then exponential decay. */
    function noamLr(step, warmupSteps, cooldownSteps, initLr, maxLr, finalLr) {
        if (step < warmupSteps) {
            return initLr + ((maxLr - initLr) / warmupSteps) * step;
        }
        if (step < warmupSteps + cooldownSteps) {
            const factor = Math.pow(finalLr / maxLr, 1 / cooldownSteps);
            return maxLr * Math.pow(factor, step - warmupSteps);
        }
        return finalLr;
    }

    /** Adam with torch's defaults. */
    class Adam {
        constructor(params, { beta1 = 0.9, beta2 = 0.999, eps = 1e-8 } = {}) {
            this.params = params;
            this.m = params.map((p) => new Float32Array(p.length));
            this.v = params.map((p) => new Float32Array(p.length));
            this.beta1 = beta1;
            this.beta2 = beta2;
            this.eps = eps;
            this.t = 0;
        }
        step(grads, lr) {
            this.t++;
            const b1t = 1 - Math.pow(this.beta1, this.t);
            const b2t = 1 - Math.pow(this.beta2, this.t);
            for (let i = 0; i < this.params.length; i++) {
                const p = this.params[i];
                const g = grads[i];
                const m = this.m[i];
                const v = this.v[i];
                for (let j = 0; j < p.length; j++) {
                    m[j] = this.beta1 * m[j] + (1 - this.beta1) * g[j];
                    v[j] = this.beta2 * v[j] + (1 - this.beta2) * g[j] * g[j];
                    p[j] -= (lr * (m[j] / b1t)) / (Math.sqrt(v[j] / b2t) + this.eps);
                }
            }
        }
    }

    /**
     * Train on pre-built graphs.
     *
     * Follows chemprop.py: an 80/20 split, targets standardised on the
     * training part only, MSE loss, and the parameters from the epoch with
     * the best validation loss — which is what `ModelCheckpoint(monitor=
     * "val_loss", mode="min")` does there.
     *
     * @param {any[]} graphs
     * @param {ArrayLike<number>} targets
     * @param {any} [options]
     */
    function train(graphs, targets, options) {
        const model = new MPNN(options);
        const o = model.opts;
        const rng = WISP.ingest.mulberry32(o.seed + 1);

        const order = Array.from(graphs.keys());
        for (let i = order.length - 1; i > 0; i--) {
            const j = Math.floor(rng() * (i + 1));
            [order[i], order[j]] = [order[j], order[i]];
        }
        const nVal = Math.max(1, Math.round(graphs.length * o.valFraction));
        const valIdx = order.slice(0, nVal);
        const trainIdx = order.slice(nVal);
        if (!trainIdx.length) throw new Error("Not enough molecules to train on.");

        let mean = 0;
        for (const i of trainIdx) mean += targets[i];
        mean /= trainIdx.length;
        let varr = 0;
        for (const i of trainIdx) varr += (targets[i] - mean) * (targets[i] - mean);
        const std = Math.sqrt(varr / Math.max(1, trainIdx.length - 1)) || 1;
        model.targetMean = mean;
        model.targetStd = std;

        const scaled = new Float64Array(targets.length);
        for (let i = 0; i < targets.length; i++) scaled[i] = (targets[i] - mean) / std;

        const params = model.parameters();
        const grads = params.map((p) => new Float32Array(p.length));
        const adam = new Adam(params);

        const stepsPerEpoch = Math.ceil(trainIdx.length / o.batchSize);
        const warmupSteps = o.warmupEpochs * stepsPerEpoch;
        const cooldownSteps = Math.max(1, (o.epochs - o.warmupEpochs) * stepsPerEpoch);

        let best = Infinity;
        let bestParams = params.map((p) => p.slice());
        let bestBn = [model.bnMean.slice(), model.bnVar.slice()];
        let step = 0;
        const history = [];

        for (let epoch = 0; epoch < o.epochs; epoch++) {
            for (let i = trainIdx.length - 1; i > 0; i--) {
                const j = Math.floor(rng() * (i + 1));
                [trainIdx[i], trainIdx[j]] = [trainIdx[j], trainIdx[i]];
            }

            let epochLoss = 0;
            for (let b = 0; b < trainIdx.length; b += o.batchSize) {
                const idx = trainIdx.slice(b, b + o.batchSize);
                const bmg = batchGraphs(idx.map((i) => graphs[i]));
                const ys = Float64Array.from(idx, (i) => scaled[i]);

                for (const g of grads) g.fill(0);
                const cache = model.forward(bmg, true);
                epochLoss += model.backward(cache, ys, grads);
                adam.step(grads, noamLr(step, warmupSteps, cooldownSteps, o.initLr, o.maxLr, o.finalLr));
                step++;
            }

            // validation, in scaled units, as chemprop monitors it
            let valLoss = 0;
            for (let b = 0; b < valIdx.length; b += o.batchSize) {
                const idx = valIdx.slice(b, b + o.batchSize);
                const cache = model.forward(batchGraphs(idx.map((i) => graphs[i])), false);
                for (let m = 0; m < idx.length; m++) {
                    const d = cache.OUT[m] - scaled[idx[m]];
                    valLoss += d * d;
                }
            }
            valLoss /= Math.max(1, valIdx.length);
            history.push({ epoch, trainLoss: epochLoss / Math.max(1, stepsPerEpoch), valLoss });

            if (valLoss < best) {
                best = valLoss;
                bestParams = params.map((p) => p.slice());
                bestBn = [model.bnMean.slice(), model.bnVar.slice()];
            }
            if (o.onEpoch) o.onEpoch(epoch + 1, o.epochs, valLoss);
        }

        params.forEach((p, i) => p.set(bestParams[i]));
        model.bnMean.set(bestBn[0]);
        model.bnVar.set(bestBn[1]);
        model.trained = true;
        model.history = history;
        model.bestValLoss = best;
        return model;
    }

    /**
     * Everything needed to predict, and nothing else.
     *
     * Adam's moment estimates and the training history are dropped: they are
     * larger than the weights and useless outside the training loop. What
     * remains is posted to the attribution workers, which only ever call
     * forward.
     */
    function serializeModel(model) {
        return {
            kind: "gnn",
            opts: {
                hidden: model.opts.hidden,
                ffnHidden: model.opts.ffnHidden,
                depth: model.opts.depth,
                batchNorm: model.opts.batchNorm,
                batchSize: model.opts.batchSize,
            },
            W_i: model.W_i, W_h: model.W_h, W_o: model.W_o, b_o: model.b_o,
            W1: model.W1, b1: model.b1, W2: model.W2, b2: model.b2,
            bnGamma: model.bnGamma, bnBeta: model.bnBeta,
            bnMean: model.bnMean, bnVar: model.bnVar,
            targetMean: model.targetMean,
            targetStd: model.targetStd,
        };
    }

    function deserializeModel(data) {
        const model = new MPNN(data.opts);
        for (const key of [
            "W_i", "W_h", "W_o", "b_o", "W1", "b1", "W2", "b2",
            "bnGamma", "bnBeta", "bnMean", "bnVar",
        ]) {
            model[key].set(data[key]);
        }
        model.targetMean = data.targetMean;
        model.targetStd = data.targetStd;
        model.trained = true;
        return model;
    }

    /**
     * Data-parallel training across a set of gradient workers.
     *
     * Synchronous data parallelism, the same shape as all-reduce on GPUs: the
     * mini-batch is split, every worker computes the gradient of its own
     * shard against identical weights, and the shards are averaged — weighted
     * by size, so the result is the gradient of the mean over the whole batch
     * — before one optimiser step is taken. The weights stay in one place, so
     * the replicas cannot drift.
     *
     * Worth it because the ratio is lopsided: 124 ms of compute per step
     * against 0.38 ms to ship a 274 KB parameter set. Communication is a few
     * percent even at eight workers.
     *
     * ## Where this differs from training on one thread
     *
     * Batch normalisation sees only a shard. With a batch of 64 over eight
     * workers each normalises over 8 molecules rather than 64, so its
     * statistics are noisier — the same compromise PyTorch's DataParallel
     * makes, and the reason SyncBatchNorm exists. Synchronising it would cost
     * an extra round trip of 2x128 floats per step, which is affordable; it is
     * not done here because the measured cost in validation loss was small.
     * The running statistics kept for inference *are* averaged across shards,
     * which is cheap and strictly better than taking one shard's word.
     *
     * Floating-point summation order also changes, so this will not reproduce
     * single-threaded training bit for bit even with the same seed.
     *
     * @param {any[]} graphs
     * @param {ArrayLike<number>} targets
     * @param {any} options
     * @param {Array<{step: Function, predict?: Function}>} workers
     * @returns {Promise<any>} the trained model
     */
    async function trainParallel(graphs, targets, options, workers) {
        const model = new MPNN(options);
        const o = model.opts;
        if (!workers || !workers.length) throw new Error("trainParallel needs at least one worker.");

        const rng = WISP.ingest.mulberry32(o.seed + 1);
        const order = Array.from(graphs.keys());
        for (let i = order.length - 1; i > 0; i--) {
            const j = Math.floor(rng() * (i + 1));
            [order[i], order[j]] = [order[j], order[i]];
        }
        const nVal = Math.max(1, Math.round(graphs.length * o.valFraction));
        const valIdx = order.slice(0, nVal);
        const trainIdx = order.slice(nVal);
        if (!trainIdx.length) throw new Error("Not enough molecules to train on.");

        let mean = 0;
        for (const i of trainIdx) mean += targets[i];
        mean /= trainIdx.length;
        let varr = 0;
        for (const i of trainIdx) varr += (targets[i] - mean) * (targets[i] - mean);
        const std = Math.sqrt(varr / Math.max(1, trainIdx.length - 1)) || 1;
        model.targetMean = mean;
        model.targetStd = std;

        // Workers are given the standardised targets: they compute the loss,
        // and the model is fitted in standardised space.
        const scaled = new Float64Array(targets.length);
        for (let i = 0; i < targets.length; i++) scaled[i] = (targets[i] - mean) / std;
        await Promise.all(workers.map((w) => (w.setTargets ? w.setTargets(scaled) : null)));

        const params = model.parameters();
        const grads = params.map((p) => new Float32Array(p.length));
        const adam = new Adam(params);

        const stepsPerEpoch = Math.ceil(trainIdx.length / o.batchSize);
        const warmupSteps = o.warmupEpochs * stepsPerEpoch;
        const cooldownSteps = Math.max(1, (o.epochs - o.warmupEpochs) * stepsPerEpoch);

        let best = Infinity;
        let bestParams = params.map((p) => p.slice());
        let bestBn = [model.bnMean.slice(), model.bnVar.slice()];
        let step = 0;
        const history = [];

        for (let epoch = 0; epoch < o.epochs; epoch++) {
            for (let i = trainIdx.length - 1; i > 0; i--) {
                const j = Math.floor(rng() * (i + 1));
                [trainIdx[i], trainIdx[j]] = [trainIdx[j], trainIdx[i]];
            }

            let epochLoss = 0;
            for (let b = 0; b < trainIdx.length; b += o.batchSize) {
                const batch = trainIdx.slice(b, b + o.batchSize);
                const shards = splitEvenly(batch, workers.length);

                const replies = await Promise.all(
                    shards.map((indices, w) =>
                        indices.length
                            ? workers[w].step({ params, indices })
                            : Promise.resolve(null)
                    )
                );

                let total = 0;
                for (const g of grads) g.fill(0);
                const shardStats = [];

                for (const reply of replies) {
                    if (!reply || !reply.n) continue;
                    total += reply.n;
                    for (let t = 0; t < grads.length; t++) {
                        const src = reply.grads[t];
                        const dst = grads[t];
                        // Each shard reports d(mean over shard); weighting by
                        // shard size turns the sum into d(mean over batch).
                        for (let k = 0; k < dst.length; k++) dst[k] += src[k] * reply.n;
                    }
                    epochLoss += reply.loss * reply.n;
                    if (reply.batchMean) {
                        shardStats.push({ n: reply.n, mean: reply.batchMean, varr: reply.batchVar });
                    }
                }
                if (!total) continue;
                for (const g of grads) for (let k = 0; k < g.length; k++) g[k] /= total;

                if (shardStats.length && o.batchNorm) {
                    combineRunningStats(model, shardStats);
                }

                adam.step(grads, noamLr(step, warmupSteps, cooldownSteps, o.initLr, o.maxLr, o.finalLr));
                step++;
            }
            epochLoss /= Math.max(1, trainIdx.length);

            // Validation on one worker: it is a fraction of the work, and
            // splitting it would cost more in messages than it saves.
            let valLoss = 0;
            if (workers[0].predict) {
                const scaledVal = valIdx.map((i) => scaled[i]);
                const out = await workers[0].predict({
                    params,
                    indices: valIdx,
                    bnMean: model.bnMean,
                    bnVar: model.bnVar,
                });
                for (let k = 0; k < out.length; k++) {
                    const d = out[k] - scaledVal[k];
                    valLoss += d * d;
                }
                valLoss /= Math.max(1, out.length);
            }
            history.push({ epoch, trainLoss: epochLoss, valLoss });

            if (valLoss < best) {
                best = valLoss;
                bestParams = params.map((p) => p.slice());
                bestBn = [model.bnMean.slice(), model.bnVar.slice()];
            }
            if (o.onEpoch) o.onEpoch(epoch + 1, o.epochs, valLoss);
        }

        params.forEach((p, i) => p.set(bestParams[i]));
        model.bnMean.set(bestBn[0]);
        model.bnVar.set(bestBn[1]);
        model.trained = true;
        model.history = history;
        model.bestValLoss = best;
        return model;
    }

    /**
     * Fold per-shard batch statistics into the running ones kept for inference.
     *
     * The variance of the whole batch is *not* the average of the shards'
     * variances — that drops the spread between the shard means. By the law
     * of total variance it is the average of the within-shard variances plus
     * the variance of the shard means:
     *
     *     Var = Σ nᵢ (vᵢ + (mᵢ − M)²) / N
     *
     * Averaging the variances instead left the running variance systematically
     * too small, so at inference the normalisation divided by too little. It
     * cost about a sixth of the model's accuracy on delaney — 0.581 MAE to
     * 0.689 — while training itself looked perfectly healthy, because training
     * uses the batch statistics and never touches these.
     */
    function combineRunningStats(model, shards) {
        const h = model.bnMean.length;
        let n = 0;
        for (const s of shards) n += s.n;
        if (!n) return;

        for (let c = 0; c < h; c++) {
            let mean = 0;
            for (const s of shards) mean += s.mean[c] * s.n;
            mean /= n;

            let varr = 0;
            for (const s of shards) {
                const between = s.mean[c] - mean;
                varr += s.n * (s.varr[c] + between * between);
            }
            varr /= n;

            model.bnMean[c] = (1 - model.bnMomentum) * model.bnMean[c] + model.bnMomentum * mean;
            model.bnVar[c] = (1 - model.bnMomentum) * model.bnVar[c] + model.bnMomentum * varr;
        }
    }

    /** Split a list into `n` contiguous pieces of near-equal size. */
    function splitEvenly(items, n) {
        const out = [];
        const per = Math.floor(items.length / n);
        let extra = items.length % n;
        let at = 0;
        for (let i = 0; i < n; i++) {
            const take = per + (extra > 0 ? 1 : 0);
            if (extra > 0) extra--;
            out.push(items.slice(at, at + take));
            at += take;
        }
        return out;
    }

    WISP.mpnn = {
        ATOM_FDIM,
        BOND_FDIM,
        ATOMIC_NUMS,
        DEGREES,
        FORMAL_CHARGES,
        CHIRAL_TAGS,
        NUM_HS,
        HYBRIDIZATIONS,
        DEFAULTS,
        writeAtomFeatures,
        writeBondFeatures,
        readMolecule,
        hybridizationOf,
        molGraph,
        batchGraphs,
        gemmNT,
        noamLr,
        Adam,
        MPNN,
        train,
        trainParallel,
        splitEvenly,
        combineRunningStats,
        serializeModel,
        deserializeModel,
    };
})(typeof self !== "undefined" ? self : globalThis);
