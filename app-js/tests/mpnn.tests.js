/* global group, test, ok, eq, deepEq, WISP */
/*
 * Unit tests for src/shared/mpnn.js.
 *
 * Agreement with chemprop — featurisation and the forward pass — is checked
 * separately in mpnn-parity.html against the real library. What is tested
 * here is everything that does not need chemprop present: the feature layout,
 * the graph construction, the learning-rate schedule, the optimiser, and the
 * hand-written gradients, which are checked against finite differences.
 */
(function () {
    "use strict";

    const M = WISP.mpnn;
    const close = (a, b, tol, msg) => {
        if (!(Math.abs(a - b) <= (tol === undefined ? 1e-9 : tol))) {
            throw new Error((msg ? msg + ": " : "") + `expected ${b}, got ${a}`);
        }
    };

    group("mpnn / feature layout");

    test("the feature widths are chemprop's", () => {
        eq(M.ATOM_FDIM, 72, "atom features");
        eq(M.BOND_FDIM, 14, "bond features");
    });

    /** A carbon in benzene, as RDKit would describe it. */
    function aromaticCarbon() {
        return {
            z: 6, totalDegree: 3, charge: 0, chiralTag: 0, totalNumHs: 1,
            hybridization: "SP2", aromatic: true, mass: 12.011,
        };
    }

    test("each property sets exactly one bit in its own block", () => {
        const out = new Float32Array(M.ATOM_FDIM);
        M.writeAtomFeatures(out, 0, aromaticCarbon());
        // 38 atomic number slots, then 7 degree, 6 charge, 5 chirality,
        // 6 hydrogen count, 8 hybridization, then aromatic and mass.
        eq(out[5], 1, "carbon is the 6th listed atomic number");
        eq(out[38 + 3], 1, "degree 3");
        eq(out[45 + 4], 1, "formal charge 0 is listed last");
        eq(out[51 + 0], 1, "no chirality");
        eq(out[56 + 1], 1, "one hydrogen");
        eq(out[62 + 2], 1, "SP2 is the third hybridization listed");
        eq(out[70], 1, "aromatic");
        close(out[71], 0.12011, 1e-6, "mass is scaled by a hundredth");
    });

    test("a value outside a block's list lands in that block's spare slot", () => {
        const out = new Float32Array(M.ATOM_FDIM);
        const atom = aromaticCarbon();
        atom.z = 92; // uranium: not in chemprop's list
        atom.totalDegree = 9;
        M.writeAtomFeatures(out, 0, atom);
        eq(out[37], 1, "unknown element");
        eq(out[38 + 6], 1, "unknown degree");
    });

    test("the atom vector has as many set bits as it has blocks", () => {
        const out = new Float32Array(M.ATOM_FDIM);
        M.writeAtomFeatures(out, 0, aromaticCarbon());
        let onehot = 0;
        for (let i = 0; i < 70; i++) if (out[i] === 1) onehot++;
        eq(onehot, 6, "one bit per one-hot block, six blocks");
    });

    test("bond features follow chemprop's slot layout", () => {
        const out = new Float32Array(M.BOND_FDIM);
        M.writeBondFeatures(out, 0, { order: 2, conjugated: true, inRing: false, stereo: 0 });
        eq(out[0], 0, "not a null bond");
        eq(out[2], 1, "double is the second listed type");
        eq(out[5], 1, "conjugated");
        eq(out[6], 0, "not in a ring");
        eq(out[7], 1, "stereo none");
    });

    test("a null bond sets only its own flag", () => {
        const out = new Float32Array(M.BOND_FDIM);
        M.writeBondFeatures(out, 0, null);
        eq(out[0], 1);
        eq(
            out.reduce((a, b) => a + b, 0),
            1,
            "nothing else is set"
        );
    });

    group("mpnn / graph construction");

    /** Three atoms in a chain, 0-1-2. */
    function chain() {
        const atom = (z) => ({
            z, totalDegree: 2, charge: 0, chiralTag: 0, totalNumHs: 2,
            hybridization: "SP3", aromatic: false, mass: 12,
        });
        return {
            atoms: [atom(6), atom(6), atom(8)],
            bonds: [
                { a: 0, b: 1, order: 1, conjugated: false, inRing: false, stereo: 0 },
                { a: 1, b: 2, order: 1, conjugated: false, inRing: false, stereo: 0 },
            ],
        };
    }

    test("every bond becomes two directed edges", () => {
        const g = M.molGraph(chain());
        eq(g.nAtoms, 3);
        eq(g.nEdges, 4, "two bonds, both directions");
        deepEq(Array.from(g.src), [0, 1, 1, 2]);
        deepEq(Array.from(g.dst), [1, 0, 2, 1]);
    });

    test("rev pairs each edge with its opposite", () => {
        const g = M.molGraph(chain());
        deepEq(Array.from(g.rev), [1, 0, 3, 2]);
        for (let e = 0; e < g.nEdges; e++) {
            eq(g.src[g.rev[e]], g.dst[e], "the reverse edge starts where this one ends");
            eq(g.rev[g.rev[e]], e, "reversing twice is the identity");
        }
    });

    test("batching offsets atom and edge indices into the combined graph", () => {
        const g = M.molGraph(chain());
        const b = M.batchGraphs([g, g]);
        eq(b.nMols, 2);
        eq(b.nAtoms, 6);
        eq(b.nEdges, 8);
        deepEq(Array.from(b.owner), [0, 0, 0, 1, 1, 1]);
        deepEq(Array.from(b.sizes), [3, 3]);
        eq(b.src[4], 3, "the second molecule's atoms start at 3");
        eq(b.rev[4], 5, "and its rev indices are offset too");
    });

    group("mpnn / schedule and optimiser");

    test("the learning rate rises linearly through warmup", () => {
        const lr = (s) => M.noamLr(s, 10, 90, 1e-4, 1e-3, 1e-4);
        close(lr(0), 1e-4, 1e-12, "starts at init_lr");
        close(lr(5), 5.5e-4, 1e-12, "halfway up");
        close(lr(10), 1e-3, 1e-9, "reaches max_lr");
    });

    test("then decays exponentially to the final rate", () => {
        const lr = (s) => M.noamLr(s, 10, 90, 1e-4, 1e-3, 1e-4);
        close(lr(100), 1e-4, 1e-9, "ends at final_lr");
        ok(lr(50) < lr(10), "decaying");
        ok(lr(50) > lr(100), "monotonically");
        close(lr(500), 1e-4, 1e-12, "and stays there afterwards");
    });

    test("Adam moves a parameter against its gradient", () => {
        const p = new Float32Array([1]);
        const adam = new M.Adam([p]);
        adam.step([new Float32Array([1])], 0.1);
        ok(p[0] < 1, "a positive gradient decreases the parameter");
        // The first step of Adam is bias-corrected to about the full rate.
        close(p[0], 0.9, 1e-3, "and by roughly the learning rate");
    });

    test("Adam scales by the gradient's own history, not its size", () => {
        const big = new Float32Array([1]);
        const small = new Float32Array([1]);
        new M.Adam([big]).step([new Float32Array([100])], 0.1);
        new M.Adam([small]).step([new Float32Array([0.01])], 0.1);
        close(big[0], small[0], 1e-6, "a hundredfold gradient gives the same first step");
    });

    group("mpnn / gradients");

    /**
     * The hand-written backward pass against finite differences.
     *
     * This is the only check that the gradients are right at all: there is no
     * autograd here to fall back on, and a sign error deep in the message
     * recursion would still train, just badly.
     */
    test("every parameter's gradient matches a finite difference", () => {
        const graphs = [M.molGraph(chain()), M.molGraph(chain())];
        // Make the two molecules differ so the batch statistics are not degenerate.
        graphs[1].V[0] = 0;
        graphs[1].V[5] = 1;
        const bmg = M.batchGraphs(graphs);
        const targets = Float64Array.from([0.4, -0.7]);

        const model = new M.MPNN({ hidden: 5, ffnHidden: 5, depth: 3, batchNorm: true, seed: 11 });
        const params = model.parameters();
        const grads = params.map((p) => new Float32Array(p.length));
        model.backward(model.forward(bmg, true), targets, grads);

        const loss = () => {
            const c = model.forward(bmg, true);
            let s = 0;
            for (let m = 0; m < targets.length; m++) {
                const d = c.OUT[m] - targets[m];
                s += d * d;
            }
            return s / targets.length;
        };

        const eps = 1e-3;
        let compared = 0;
        let skipped = 0;
        for (let t = 0; t < params.length; t++) {
            const p = params[t];
            const stride = Math.max(1, Math.floor(p.length / 5));
            for (let i = 0; i < p.length; i += stride) {
                const orig = p[i];
                p[i] = orig + eps;
                const up = loss();
                p[i] = orig;
                const mid = loss();
                p[i] = orig - eps;
                const down = loss();
                p[i] = orig;

                // ReLU makes the loss piecewise linear, and a finite step can
                // step over a kink — where the one-sided slopes disagree and
                // no single derivative exists. Those points say nothing about
                // whether the backward pass is right, so they are skipped
                // rather than fudged into passing.
                const slopeUp = (up - mid) / eps;
                const slopeDown = (mid - down) / eps;
                if (Math.abs(slopeUp - slopeDown) > 1e-4) {
                    skipped++;
                    continue;
                }
                compared++;
                close(grads[t][i], (up - down) / (2 * eps), 1e-4, `tensor ${t} entry ${i}`);
            }
        }
        ok(compared > 25, `compared ${compared} entries (skipped ${skipped} at ReLU kinks)`);
    });

    test("training reduces the loss on data it can fit", () => {
        // Target is the atom count, which the network can read off directly.
        const graphs = [];
        const targets = [];
        for (let n = 2; n <= 9; n++) {
            const atoms = [];
            const bonds = [];
            for (let i = 0; i < n; i++) {
                atoms.push({
                    z: 6, totalDegree: 2, charge: 0, chiralTag: 0, totalNumHs: 2,
                    hybridization: "SP3", aromatic: false, mass: 12,
                });
                if (i) bonds.push({ a: i - 1, b: i, order: 1, conjugated: false, inRing: false, stereo: 0 });
            }
            graphs.push(M.molGraph({ atoms, bonds }));
            targets.push(n);
        }
        const model = M.train(graphs, targets, {
            hidden: 12, ffnHidden: 12, epochs: 40, batchSize: 4, seed: 5, valFraction: 0.25,
        });
        const first = model.history[0].trainLoss;
        const last = model.history[model.history.length - 1].trainLoss;
        ok(last < first, `loss fell from ${first.toFixed(4)} to ${last.toFixed(4)}`);
        ok(model.trained, "and the model is marked trained");
    });

    test("predictions come back in the original target units", () => {
        const graphs = [];
        const targets = [];
        for (let n = 2; n <= 7; n++) {
            const atoms = [];
            const bonds = [];
            for (let i = 0; i < n; i++) {
                atoms.push({
                    z: 6, totalDegree: 2, charge: 0, chiralTag: 0, totalNumHs: 2,
                    hybridization: "SP3", aromatic: false, mass: 12,
                });
                if (i) bonds.push({ a: i - 1, b: i, order: 1, conjugated: false, inRing: false, stereo: 0 });
            }
            graphs.push(M.molGraph({ atoms, bonds }));
            targets.push(n * 100);
        }
        const model = M.train(graphs, targets, {
            hidden: 8, ffnHidden: 8, epochs: 10, batchSize: 4, seed: 2, valFraction: 0.25,
        });
        const out = model.predictGraphs(graphs);
        // Targets are in the hundreds; a model predicting standardised units
        // would come back near zero.
        ok(Math.max(...out) > 50, `predictions are on the target's scale, got ${out[0].toFixed(1)}`);
    });
})();
