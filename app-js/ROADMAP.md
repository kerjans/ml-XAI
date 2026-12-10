# Roadmap — porting WISP to a single JavaScript application

Branch: **`js-port`**

## 1. What we are doing

WISP today is a **hybrid**: a Python library (RDKit, scikit-learn, Chemprop, SHAP, `mmpdb`,
matplotlib) wrapped in a Tornado web server, with a thin browser front-end that is mostly a
viewer for PNGs the server rendered. The browser already does two things natively — the MMP
ridgeline plot in D3 and live molecule rendering with RDKit.js — and everything else is a
round trip to Python.

**The goal of this branch is to collapse that hybrid into one client-side JavaScript
application**: upload a dataset, auto-train a model, compute explanations, evaluate them
against matched molecular pairs, and draw every result — all in the browser, with no Python
server in the loop.

Stack: **TypeScript + D3.js + RDKit.js (WebAssembly)**. Additional WebAssembly is on the table
if it turns out to be necessary, but the working assumption — supported by the capability audit
in §3 — is that we can do this with JS/TS on top of the stock RDKit.js build.

### Why it is worth doing

- **Zero install, zero server.** The current public deployment needs a host, a CAPTCHA, a
  cookie session, and a 4-worker process pool. A static bundle needs none of that.
- **Data never leaves the machine.** Chemical structures are often confidential; this removes
  the upload entirely, which is a stronger guarantee than any privacy policy.
- **The results become interactive.** Today's heatmaps and parity plots are 300 dpi PNGs. As
  SVG/Canvas they get hover, zoom, linked selection, and "click a point in the parity plot to
  see that molecular pair" — which is what the method is actually for.
- **One language, one build.** No duplicated tab/route wiring between `app.py`, `site.html`,
  and `ui.js`.

### Non-goals

- Not a rewrite of the science. The algorithms are fixed; see
  [FEATURES_TO_PORT.md](FEATURES_TO_PORT.md) for the specification we are implementing against.
- Not bit-for-bit numerical reproduction of scikit-learn. See the fidelity policy in §6.
- Not a replacement for the Python library as a *library*. The notebooks and the paper
  reproduction stay on Python; this is the application.

---

## 2. Target architecture

```
┌─ UI thread ─────────────────────────────┐
│  app shell, tabs, D3 charts             │
│  RDKit.js (depiction only)              │
│  IndexedDB  ← jobs, artifacts, datasets │
└────────────┬────────────────────────────┘
             │ structured-clone messages
┌────────────▼────── Worker pool ─────────┐
│  RDKit.js (WASM) per worker             │
│  featurize · train · attribute · MMP    │
└─────────────────────────────────────────┘
```

Decisions behind this shape:

- **Workers, not the main thread.** Atom attribution is ~58 000 model predictions for a
  400-molecule dataset (measured, §7). That must not block the UI, and it parallelizes
  perfectly over molecules — the Python code already chunks it 256 at a time.
- **One RDKit.js instance per worker.** The WASM module is ~6.9 MB; it is instantiated once per
  worker and reused.
- **IndexedDB replaces the per-job `working_dir`.** The current app already keeps the *job list*
  in `localStorage` and stores artifacts server-side; we keep the same mental model (a job is a
  named, dated, re-openable result set) and move the artifacts into IndexedDB. `localStorage` is
  too small for heatmaps and too lossy to rely on.
- **The message protocol mirrors today's HTTP handlers** (`guessColumns`, `submitJob`,
  `jobStatus`, `heatMaps`, `mmpOverview`, `modelPerf`, `featureImportance`). Keeping that seam
  means the UI port and the compute port can proceed independently, and a server-backed mode
  stays possible if we ever want it for very large datasets.
- **Charts are SVG via D3, heatmaps are Canvas.** Scatter/histogram/violin/ridgeline are
  vector; the molecule heatmap needs a smooth scalar field behind the structure, which is a
  Canvas job (§4.6).

**No toolchain.** There is no Node, no npm, no bundler and no transpiler anywhere in this
project — plain ES modules and plain JavaScript (with JSDoc annotations for editor type
checking), served as static files. RDKit.js and D3 are **vendored into the repository** with
recorded checksums rather than fetched from a CDN at runtime, so the dependency set is pinned,
auditable and works offline. No UI framework either: the shell is seven tabs and a sidebar, and
the existing CSS carries over nearly as-is.

Two consequences worth knowing:

- The compute worker is a **classic** worker, not an ES module worker, because `importScripts`
  is the only way to load the vendored Emscripten/UMD builds. The worker message contract lives
  in `src/shared/protocol.js`, a classic script that `index.html` loads with a `<script>` tag
  and the worker loads with `importScripts` — one file, both sides, no build step to keep them
  in sync.
- ES modules, Web Workers and WebAssembly cannot be loaded from a `file://` URL, so the
  directory must be served over HTTP. `make serve` uses Python's `http.server`; any static
  file server works. Deployment is a plain file copy.

---

## 3. Capability audit — what RDKit.js actually gives us

**This was measured, not assumed.** `@rdkit/rdkit@2025.3.4-1.0.0` was loaded in a browser and
its API probed directly. Two things are worth recording because both contradict the obvious
expectation:

- The package's shipped `dist/index.d.ts` is **incomplete**. It documents only
  `get_morgan_fp` and `get_pattern_fp`, but the WASM in the same package also exports
  `get_maccs_fp`, `get_rdkit_fp`, `get_atom_pair_fp` and `get_topological_torsion_fp`. Trust the
  runtime, not the types.
- There is **no `RWMol`**, so atoms cannot be edited through the API — which is exactly what
  WISP's primary attribution method needs. A molblock round-trip works and is verified below.

### 3.1 Available and sufficient

| Need | API | Verified result |
|---|---|---|
| Parse SMILES / molblock, canonical SMILES | `get_mol`, `get_smiles` | ✓ |
| Parse without sanitizing | `get_mol(smi, '{"sanitize":false}')` | ✓ |
| Morgan 2048 bit, radius 2 | `get_morgan_fp('{"radius":2,"nBits":2048}')` | ✓ 2048 bits |
| RDK path FP, `maxPath=7` | `get_rdkit_fp('{"maxPath":7,"nBits":2048}')` | ✓ 2048 bits; **`maxPath` is honoured** (26 on-bits at 7 vs 8 at 2) |
| MACCS keys | `get_maccs_fp()` | ✓ **167 bits** — matches RDKit Python |
| SMARTS substructure matching | `get_qmol` + `get_substruct_matches` | ✓ returns `{atoms:[…], bonds:[…]}` — gives us the external-bond test MMP index resolution needs |
| Molecular graph access | `get_json()` (CommonChem), `get_num_atoms/bonds`, `get_frags` | ✓ compact `{atoms:[{impHs}], bonds:[{atoms:[i,j]}]}` with a `defaults` block |
| Depiction with per-atom highlights | `get_svg_with_highlights`, `draw_to_canvas_with_highlights` | ✓ |
| 2D coordinates | `get_molblock` / `set_new_coords` | ✓ |
| H handling | `add_hs`, `remove_hs` | ✓ |

**Atom mutation, verified working.** `CCO` → rewrite the element symbol at columns 31–34 of the
V2000 atom block → re-parse → `CCN`. An invalid mutation (aromatic ring C → F) returns
**`null`** rather than throwing, which maps cleanly onto the Python code's
`try/except → skip` behaviour. This is the key enabler for §4.5.

### 3.2 Missing — and the plan for each

| Gap | Impact | Plan |
|---|---|---|
| **Descriptor block.** `get_descriptors()` returns **43** descriptors; Python uses all of `Chem.Descriptors.descList` (~210). | The `fast_run` path the web app uses selects between `RDK_Fingerprint` and this block, and the feature-importance plot is labelled with its names. In our test run the descriptor block **won** (r² 0.89, top feature `MolLogP`). A 43-wide block is a materially different feature set. | Start with the 43. Add the handful that matter most (`MolLogP`/`MolMR` are present as `CrippenClogP`/`CrippenMR`; `BertzCT`, `qed`, the `PEOE_VSA`/`SlogP_VSA` families are not) in TS over the `get_json` graph, driven by what actually ranks in parity testing. **Document the difference rather than hide it.** |
| **MolStandardize.** No `ChargeParent`, `Normalizer`, `Reionizer`, `MetalDisconnector`, `TautomerEnumerator` — confirmed absent from the module. | Standardization is step 3 of the pipeline and changes `smiles_std`, hence duplicate filtering, hence the MMP database. | **Measured** (1800 molecules across six bundled datasets, §7.1): `Normalizer` + `Reionizer` + `MetalDisconnector` change **nothing** beyond `ChargeParent` — zero additional differences on every dataset. Tautomer canonicalization changes **7%** of molecules (3–12% by dataset) but collapses **zero** additional duplicates. So: implement largest-fragment + neutralize, isotope stripping and stereo removal; skip the three no-op transforms; treat canonical tautomerization as optional. |
| **Morgan bit → atom info map.** `includeBitInfo` is accepted but ignored (returns the plain bit string). | Blocks SHAP attributions, which map per-bit SHAP values onto atoms via the bit-info map. | Reimplement ECFP/Morgan in TS over the `get_json` graph, recording `(bit → [(atom, radius)])`. The algorithm is well specified and we can validate bit-for-bit against `get_morgan_fp`. Only needed for the SHAP method, which is **disabled in the deployed app** — so it lands in a later phase. |
| **`SimilarityMaps`.** Not exposed. | Heatmaps and the RDKit fingerprint-ablation attributor. | Heatmaps: render the Gaussian field ourselves on Canvas from molblock 2D coordinates (§4.6). Ablation attributor: reimplement per-atom fingerprint ablation on our own fingerprint code. |
| **`mmpdb`.** External Python CLI; no JS equivalent exists. | The entire MMP half of WISP. | Implement single-cut fragmentation + indexing in TS (§4.7). This is the single largest new piece of work. |
| **scikit-learn.** No models, no `HalvingRandomSearchCV`, no `StandardScaler`. | Model training. | Implement a small model zoo in TS (§4.4). |
| **SHAP.** | SHAP attributions. | TreeSHAP over our own tree models, later phase. |
| **Chemprop D-MPNN.** | The GNN option. | **Already disabled in the deployed app** (`use_GNN=False`). Treat as a stretch goal; see §8. |

---

## 4. Work breakdown

Phases are ordered so that something runnable exists early and each phase is independently
testable. Phases 1–6 reach parity with the **deployed** app; phase 8 covers the `[full]`
library features.

### Phase 0 — Scaffolding ✅ done

Lives in [app-js/](app-js/). Buildless project layout, vendored dependencies, worker pool with
one RDKit instance per worker, IndexedDB schema (datasets / jobs / artifacts), the job model
(`<timestamp>__<hex>`, name, status, captured stdout/stderr, progress), and the app shell
ported from `site.html` + `style.css` — collapsible sidebar, seven tabs, log/err modal.

Verified in a browser end to end on `examples/delaney-processed.csv` (1128 rows):

- Boots with `RDKit 2025.03.4 · 4 worker(s)`, no console errors.
- **Column inference is real**, not mocked: of the 10 columns, `smiles` was the only one
  detected as molecules, and the target defaulted correctly to the last numeric column.
- A job runs through all six stages, logs 22 lines, persists to IndexedDB, and reloads.
- All seven panels render: Models table, parity scatter (226 points), importance bars,
  WISP stat cards, MMP ridgeline (12 densities, 400 jittered points with molecule-pair
  tooltips), and the heatmap gallery (16 per page, 71 pages, shared colour bar).
- **`get_svg_with_highlights` is confirmed working** with
  `{atoms, highlightAtomColors, highlightRadius, width, height}` — 3 coloured ellipses versus 0
  in a plain depiction. Per-atom colouring needs no custom WASM build, which further supports
  the decision in §5.1.

At this point the pipeline was still a **mock**: `runJob` walked the real stage list and read
the real molecules and atom counts, then fabricated the numbers. Every panel showing
fabricated output carried a banner saying so, so no mock value could be mistaken for a result.
Phases 2–6 replaced the stage bodies one at a time; **as of phase 6 nothing is mocked** and the
banner machinery is gone.

### Phase 1 — Data in ✅ done

Ingest lives in `app-js/src/shared/ingest.js`, a dual-loaded classic script so the compute
worker and the browser test page use the identical code. It takes an `isMolecule` callback
rather than importing RDKit, which keeps the whole module testable without instantiating
WebAssembly.

Delivered: delimiter sniffing; RFC-4180 quoting, CRLF, BOM, blank and short rows, and
duplicate/blank header names; SDF parsing with data fields and the title line; column
inference producing `all_columns` / `all_smiles_columns` / `all_float_columns`; whole-dataset
validation; the 5000-row cap with seeded sampling; job-name-from-filename. Plus the **dataset
preview the Python UI had a `TODO` for**,
as a new first tab: parsed format and row count, how many SMILES parse, how many targets are
numeric, how many rows are genuinely usable, inferred task type, warnings for dropped rows and
downsampling, rendered molecules, and a preview table with the chosen columns highlighted.
Changing a column re-validates the whole file, so the panel always shows what Submit would run
on.

Deliberate divergences from Python, all documented in the source:

- **Delimiter sniffing scores candidates** instead of taking the first that does not raise.
  pandas almost never raises, so a tab-separated file whose cells contain commas came back as a
  single column; there is a test for exactly that case.
- **The job name is not overwritten** once the user has edited it. Python re-set it on every
  upload, discarding a typed name.
- **Column defaults are applied at all.** `GuessColumnsHandler` computed `smiles_col` and
  `target_col` and sent them to the browser, but the two lines in `ui.js` that would apply them
  are commented out, so the guess was dead code: a Python user got whatever the browser
  pre-selected, which is the first entry of the alphabetically sorted candidate list. We apply
  an explicit default (last `smi`-named column; last numeric column). Both rules — ours and
  Python's effective one — are arbitrary, since neither can know which property the user wants
  to model. Kept as-is by decision; the Dataset panel makes the pick visible and cheap to
  change, which is the real mitigation. Worth revisiting with a smarter heuristic (exclude
  identifier-like columns, prefer property-sounding names).
- **Guessing reads the whole file.** Python inferred columns from `nrows=30`, so its dtype
  detection ran on a 30-row sample; we validate every row, which is what lets the Dataset panel
  report exact usable-row counts.

Verification — 44 browser tests (`app-js/tests/`, no test runner, no Node), plus end-to-end
checks in the browser: `examples/delaney-processed.csv` reports 1128 rows with 100% valid
SMILES and 100% numeric targets; an 8-record SDF fixture generated with RDKit parses to 4
columns with SMILES derived from the molblocks and the `_Name` title extracted; switching the
target column re-validates; a full job still runs with no console errors.

### Phase 2 — Chemistry core ✅ done

Three new dual-loaded modules, all reaching RDKit only through an injected adapter so they stay
testable without WebAssembly:

- **`molblock.js`** — V2000 parse / edit / serialise. Since RDKit.js exposes no `RWMol`, every
  structural edit goes through the molblock as text. Also the foundation for the Phase 4 atom
  mutator, which currently does ad-hoc column slicing.
- **`standardize.js`** — the measured-useful subset: largest fragment, selective uncharging,
  isotope stripping, stereo removal, plus `filterDuplicates` with the
  drop-the-whole-group-on-conflicting-targets rule. `Normalizer`/`Reionizer`/`MetalDisconnector`
  are skipped as measured no-ops (§7.1); canonical tautomerization is not implemented.
- **`features.js`** — all four blocks: Morgan 2048/r2, RDK `maxPath=7`, MACCS 167, descriptors.

Stages 1 and 2a of the worker became real here; model training, attributions, MMPs and
analytics were still mock at this point.

**Parity against Python** (`app-js/tests/standardize-parity.html`, first 200 molecules of
`examples/delaney-processed.csv`):

| Comparison | Result |
|---|---|
| vs Python with tautomerization **disabled** — the like-for-like test | **200 / 200 exact** |
| vs Python's **full** pipeline | 192 / 200 (the 8 are the tautomer step we skip) |
| JS standardization failures | 0 |

Whole-dataset cross-check on all 1128 delaney rows — JS and Python agree exactly: 1128/1128
standardized, 7 duplicate groups collapsed, 6 dropped for conflicting targets, **1109 retained**
either way. Python produces the same 1109 with *and* without tautomerization, independently
confirming the §7.1 finding that the tautomer step collapses no additional duplicates.

**A real bug the parity test caught.** The first run matched only 188/200, and every mismatch
was a nitro group: the uncharger was stripping the `[O-]` of `[N+](=O)[O-]` to give
`[N+](=O)O`, a different molecule. Valence alone is not enough — a charge bonded to an opposite
charge is structural (nitro, N-oxides, azides, ylides) and must be left alone, while *separated*
opposite charges (a zwitterion, a counter-ion) should still be neutralised. With that rule the
match went to 200/200. This is the case for parity testing early rather than at Phase 7.

Measured featurization cost for 1109 molecules: Morgan 206 ms, RDK 639 ms, MACCS 479 ms,
descriptors 599 ms. The descriptor block comes out **43 wide against Python's ~210**, as
predicted in §3.2.

Deferred: the graph utility layer over `get_json` moves to Phase 5, where the MMP fragmenter is
its first real consumer — building it now would be speculative.

### Phase 3 — ML core ✅ done

Hand-written, per the decision in §5.1, after the benchmark showed Pyodide's penalty is
threading rather than WASM and that a sparse-aware JS implementation can beat it on
fingerprints.

- **`ml.js`** — seeded PRNG, `StandardScaler`, the 80/20 split, `KFold`, the metric set
  (both `r²` as squared Pearson *and* `R2` as `1 − RMSE_z²/RMSE_n²`, which WISP reports
  separately; plus accuracy / weighted precision / recall / F1 / confusion matrix),
  successive-halving random search, and permutation importance.
- **`trees.js`** — binning, a best-first histogram tree, `RandomForest` and
  `HistGradientBoostingRegressor`.

Two design notes. Everything trains on **binned** features, as LightGBM and sklearn's
HistGradientBoosting do; sklearn's RandomForest searches exact thresholds instead, so the
forest here is a close approximation rather than a reproduction. And the classifier is simply
the regressor on 0/1 targets: for two classes the Gini criterion is `2p(1-p)` and the variance
of a 0/1 variable is `p(1-p)`, so the split chosen is identical and the leaf value already *is*
the class probability — which is exactly what `ProbabilisticRandomForest` returns.

The `StandardScaler` of Python's pipeline is deliberately skipped for tree models. Scaling
cannot change a tree's splits, since they depend only on the order of values.

**Measured against Python on the full 1128-molecule delaney set**, both running `fast_run`:

| | JavaScript | Python |
|---|---|---|
| best feature block | descriptors (43) | mordred (~210) |
| cross-validated MAE | 0.663 | 0.466 |
| test r² | 0.849 | 0.916 |
| test MAE | 0.576 | 0.444 |
| training time | ~2 s | ~40 s |

Python is better, and **the reason is the descriptor gap from §3.2, not a defect**: the
featurization itself was verified identical — RDKit.js's `CrippenClogP` equals Python's
`MolLogP` to four decimals, as do `CrippenMR` and `NumHeavyAtoms`. Python's model leans almost
entirely on `MolLogP` (importance 0.98) with support from `BertzCT`, `MaxAbsPartialCharge` and
the VSA families — and of those we only have `CrippenMR` and `Chi1v`. Our model substitutes
`NumHeavyAtoms` (0.86) as the dominant feature, which is chemically reasonable for solubility
but is a different model.

So the port reached the same conclusion with a weaker fit — until the descriptors were ported.

### Phase 3b — closing the descriptor gap ✅ done

`app-js/src/shared/descriptors.js`, with the exact tables extracted from the installed RDKit
into a generated `descriptor_data.js` (85 fragment SMARTS, 110 Crippen patterns, VSA bin
boundaries, Bondi radii) rather than retyped.

**178 of RDKit's 217 descriptors implemented; 176 match exactly** on 128 molecules
(`app-js/tests/descriptor-parity.html`):

| Group | Count | Status |
|---|---|---|
| `fr_*` fragment counts | 85 | exact |
| `SlogP_VSA`, `SMR_VSA` | 22 | exact except 2 (below) |
| `EState_VSA`, `VSA_EState` | 21 | exact |
| `Chi0-4` n and v | 12 | exact, **computed here rather than taken from RDKit.js** |
| EState extremes, weights, counts | ~15 | exact |
| taken natively from RDKit.js | 43 | exact |
| **not implemented** | **39** | BCUT2D (8), PEOE_VSA (14) and the 4 partial charges — all needing Gasteiger charges, whose parameter table is compiled into RDKit's C++ and is in no data file we can extract; plus `Ipc`, `AvgIpc`, `qed`, `SPS`, `FpDensity*` |

**Effect on the model**, same 1128-molecule delaney set:

| | 43 descriptors | 178 descriptors | Python (~210) |
|---|---|---|---|
| cross-validated MAE | 0.663 | **0.535** | 0.466 |
| test r² | 0.849 | **0.896** | 0.916 |
| test MAE | 0.576 | **0.508** | 0.444 |

Most of the remaining difference is plausibly the Gasteiger-dependent group: `MaxAbsPartialCharge`
was Python's third most important feature.

Four findings worth recording, three of them in RDKit.js rather than in this port:

- **`chi2n` and `chi2v` are wrong in RDKit.js** — they return 0 for almost every molecule. The
  Chi family is therefore computed here instead, which is checkable because orders 0, 1, 3 and 4
  agree with RDKit.js and order 2 agrees with Python.
- **`get_descriptors()` rounds to about six significant figures**, so the 43 native values carry
  ~1e-5 of error before any of our code runs. The parity threshold is set at 2e-5 for that
  reason, which still cleanly separates rounding from real differences.
- **`get_substruct_matches` cannot disable uniquify** — it takes no options. Python's Crippen
  assignment uses `uniquify=False` so a symmetric pattern offers both orientations; we see one.
  Measured cost: `SMR_VSA7` and `SMR_VSA9` differ on 1 molecule in 128 (an alkyne).
- Porting `_pyLabuteHelper` turned up two of my own bugs that the parity run caught at once: an
  operator-precedence slip (`Rj*Rj - (Ri-dij)**2/dij` divides only the squared term) and a
  hydrogen loop that ran once per implicit hydrogen instead of once per atom.

Deriving RDKit's Chi path rule took three iterations against the reference, and the rule is not
obvious: paths are enumerated over **bonds**, a path may close back onto an atom it already
visited — and that atom need not be the start — but the repeated atom is counted once *only*
when it is the start. Cyclopropane, cyclobutane, benzene and a phenyl epoxide each pin down a
different part of it, and all four are now unit tests.

Descriptor computation costs ~1.5 ms per molecule. The first wiring attempt took 12.6 ms because
the worker's adapter re-parsed the structure for every one of the ~195 SMARTS queries; the
adapter now caches the most recent molecule.

### Phase 3c — Gasteiger charges, and what they did not fix

`app-js/src/shared/gasteiger.js` implements Gasteiger-Marsili partial charges, taking the
iteration and the parameter table from RDKit's own
`Code/GraphMol/PartialCharges/GasteigerCharges.cpp` and `GasteigerParams.cpp`. This is the one
table that could not be extracted from the installed RDKit — it is compiled into the C++ — so
it was fetched from the published source rather than recalled. That unlocks `PEOE_VSA1-14` and
the four partial-charge descriptors: **196 of 217 implemented, 178 exact**, with the 18
charge-derived ones agreeing on 93–97% of molecules.

The approximation that costs those few percent is hybridization. RDKit reads
`atom->getHybridization()`; `get_json` does not carry it, so it is perceived from the graph —
steric number first, then a conjugation rule. Deriving that rule took three rounds against
RDKit:

- Counting double bonds is not enough. The phosphorus of a thiophosphate has one double bond
  but four connections, so it is sp3. Steric number fixes that.
- Sterics alone are not enough either. RDKit calls **every** oxygen in aspirin SP2 — the ester
  and the acid `-OH` included — because each sits beside a carbonyl or an aromatic ring. Without
  promotion the charges come out visibly too small.
- Promotion must be restricted to **carbon** or aromatic neighbours. Conjugation does not pass
  through a hypervalent centre: RDKit keeps a thiophosphate's thioether sulfur and a
  sulfonamide's nitrogen SP3. Promoting on any π neighbour broke both classes.

What remains is concentrated in nitro groups and other charged conjugated systems, where
`splitChargeConjugated` needs bond-conjugation flags that `get_json` does not expose.

**The honest headline: this did not close the gap to Python.**

| | 178 descriptors | 196 descriptors | Python (~210) |
|---|---|---|---|
| cross-validated MAE | 0.535 | 0.556 | 0.466 |
| test r² | 0.896 | 0.894 | 0.916 |
| test MAE | 0.508 | 0.502 | 0.444 |

`PEOE_VSA6` became the second most important feature, so the model does use them — but the net
effect is within noise. That falsifies the expectation recorded in Phase 3b, where the
Gasteiger group looked like the main remaining lever because `MaxAbsPartialCharge` was Python's
third most important feature.

**So the residual gap is not the descriptors.** At 196 features against Python's 210 the
cross-validated MAE is still 19% worse, which points at the model rather than the inputs:
exact-threshold splits instead of binned ones, a different hyperparameter search trajectory, and
sklearn's larger default ensemble. Anyone wanting to close it further should start there, not
with the 21 descriptors still missing (BCUT2D, `Ipc`, `AvgIpc`, `qed`, `SPS`, `FpDensity*`).

### Phase 4 — Attributions and heatmaps ✅ done

`app-js/src/shared/attribution.js` ports `atom_attributor_vec.py`: 12 organic symbols, invalid
mutations skipped, originals and mutants predicted in one batch, `mean(y_org − y_mut)` per atom,
and the global-σ normalization that keeps one colour scale comparable across the dataset.

**Verified element by element against Python** (`app-js/tests/attribution-parity.html`). The
check uses the carbon-counting model from WISP's own `test_atom_attributor.py`, which makes the
attributions model-independent and therefore directly comparable:

| molecule | JavaScript | Python |
|---|---|---|
| `CCOCC` | `[1, 1, -0.1429, 1, 1]` | identical |
| `c1ccccc1O` | `[1, 1, 1, 1, 1, 1, -0.0909]` | identical |
| `CC(=O)N` | `[1, 1, -0.1429, -0.0909]` | identical |

The fractions are the tell: −1/7 and −1/11 mean the same mutants survived sanitization and the
same counts went into each mean, so the enumeration matches rather than merely approximating.

The heatmap renderer now includes **the per-molecule endpoint rescaling**, which is the part
that looks decorative and is not. RDKit's similarity maps scale colour to each molecule's own
range, which on its own would make a molecule with tiny attributions look exactly as vivid as
one at the dataset extreme. So each endpoint is first faded toward white by
`clamp(this_extreme / overall_extreme, 0, 1)`. WISP's source cites
[rdkit#7937](https://github.com/rdkit/rdkit/issues/7937) for it, and dropping it would quietly
make the gallery incomparable. Also ported: the 70th-percentile `vmax` for regression against a
fixed `0.7` for classification, weight clipping, and the `< 2` atom skip.

**Cost.** Attribution is by far the most expensive stage, as it is in Python: 1109 molecules
with 14,731 heavy atoms means up to ~162,000 mutant predictions. Mutants are deduplicated before
featurization, since the same local change recurs constantly across a dataset.

### Phase 4b — parallel attribution ✅ done

A job occupies one pool worker for its whole life, so while attribution ground through 80% of
the runtime the other three workers sat idle. They are now used.

- `trees.js` gained `serializeModel` / `deserializeModel`. The saving that makes this practical
  is dropping `binning.bins` — the discretised *training* matrix, megabytes of it, useless once
  the trees exist. Only the thresholds are needed to bin new rows.
- A **delegation channel** lets a worker ask the main thread to run work on the pool: the worker
  posts `DELEGATE`, the main thread fans the molecules out with `run()`, and the answer comes
  back as `DELEGATE_RESULT`. Returning null means "nothing free to help", and the asking worker
  falls back to doing it itself — so a single-core machine still works.

| | serial | parallel (3 helpers) |
|---|---|---|
| attribution | 117 s | **44.0 s** |
| whole run | 140.3 s | **67.4 s** |

2.7x on the stage and 2.1x end to end, against a ceiling of 3x. **The results are identical**:
the same σ = 0.6426, the same normalised spread of exactly 1.0000 over all 14,731 atoms, the
same model metrics.

Two things this turned up:

- **A guard that matched everything.** The worker distinguishes a delegation reply from a
  request with `data.type === WISP.DELEGATE_RESULT`. Ordinary requests carry no `type`, so when
  that constant was `undefined` the comparison was `undefined === undefined` — true for every
  message — and the worker answered none of them. The app simply hung at "starting…" with an
  empty console. The constant was undefined because of the next item.
- **Caching had been lying for a while.** `python3 -m http.server` lets the browser hold ES
  modules, workers and `importScripts` results, so edited files kept running their old versions
  with no visible sign. It had already cost time on the test page twice. `app-js/serve.py` now
  serves the same files with caching switched off, and `make serve` uses it.

### Phase 5 — MMP engine ✅ generation done

`app-js/src/shared/mmpdb.js` is a single-file port of the parts of
[mmpdb](https://github.com/rdkit/mmpdb) WISP uses, targeting **mmpdb 2.1** (the pinned
version), with no WebAssembly beyond RDKit.js itself.

Implemented: the default cut SMARTS and fragment options from `config.py`; single-cut
fragmentation yielding both constant/variable assignments as `make_single_cut` does;
**up-enumeration** of stereocentres the cut creates; hydrogen substitution by the mechanism
mmpdb actually uses (matching a constant's with-H form against whole molecules); the
`max_variable_ratio` filter; constant-group pairing with mmpdb's row order; and the
largest-constant-per-compound-pair rule from `create_MMPs.py`.

Bonds are cut by editing the molblock, since RDKit.js exposes no `RWMol` — the Phase 2
`molblock.js` layer pays for itself here.

**Parity against the real mmpdb CLI** (`app-js/tests/mmp-parity.html`, 405 WISP-standardized
molecules from `examples/delaney-processed.csv` plus hand-picked cases):

| | |
|---|---|
| pairs produced | **163 / 163 exact** |
| missing | 0 |
| extra | 0 |
| time | 1.9 s |

Two things the parity run caught that reading the source had not:

- **A cut can create a stereocentre the molecule did not have.** Removing one methyl of an
  isopropyl makes the attached carbon chiral, and mmpdb enumerates both configurations. The
  first implementation assumed achiral input meant achiral output and lost two pairs. RDKit.js
  cannot set a chiral tag, so each configuration is produced by marking a bond from the centre
  as a wedge and then a hash, against coordinates inherited from the parent.
- **Hydrogen substitutions are not per-atom fragmentations.** `get_hydrogen_fragmentations` is
  only used by mmpdb's `predict`/`transform` commands. `index` instead stores each constant's
  with-H form and matches it against whole molecules — which is also what makes the
  up-enumerated chiral constants pair correctly.

Also worth recording: **RDKit.js returns `"{}"`, not `"[]"`, when a substructure query has no
matches**, so a bare `|| []` is not enough.

In the pipeline on all 1109 delaney molecules: 1045 pairs in 3.65 s, 944 after the
largest-constant rule, and the MMP Overview chart now shows 110 real transformation rules.

**Atom index resolution is now done too** (`resolveAtomIndices` in the same file): the
constant is stripped of its attachment labels, split on `.`, and each piece matched as SMARTS,
preferring the match with **exactly one bond to the rest of the molecule**. Where Python leaves
`best_match` as `None` and then crashes on `set.update(None)`, this falls back to the first
match and reports `ambiguous`, so a pathological pair degrades instead of killing the run.
That is the input Phase 6's Δ-attribution analytics needs.

### Phase 6 — WISP analytics ✅ done

The question the whole tool exists to answer, and the last mocked output. `src/shared/wisp.js`
holds it, deliberately free of chemistry: atom index lists arrive already resolved, so the
module is pure arithmetic and can be tested on its own.

Three Δ quantities per pair, each molecule 1 minus molecule 2 — **whole** (every atom),
**fragment** (the atoms that differ) and **constant** (the atoms they share) — then r² against
Δprediction and Δreference, sign-agreement accuracy, and the both-in-train / both-in-test
split. Python reports a squared *correlation*, not a coefficient of determination: it cannot go
negative and does not care about scale, only that the two move together. The port keeps that,
including `np.corrcoef`'s NaN on a zero-variance group and `np.std`'s `ddof=0`.

Pairs that straddle the split belong to neither set in Python. The port counts them and says
so (`nMixed`) rather than letting 282 of 944 pairs vanish silently.

**Parity: 45/45 exact** against the real Python functions (`tests/wisp-parity.html`), covering
every aggregate, every per-pair Δ, and the constant histogram bin for bin.

On delaney (944 pairs; 624 both-train, 38 both-test, 282 straddling):

| | training | test |
|---|---|---|
| r² Δpred vs Δattr (whole) | 0.62 | 0.82 |
| r² Δpred vs Δattr (variable) | 0.75 | 0.89 |
| sign accuracy (whole) | 75.6% | 71.1% |
| sign accuracy (variable) | 83.0% | 84.2% |
| r² Δreference vs Δattr | 0.55 | 0.73 |

The variable part explains the change better than the whole molecule does, which is the result
the method is supposed to produce: the atoms that differ are the ones doing the work.

**One honest caveat about the variable-part correlation.** Its scatter has a tight straight
line of 228 points running through the diffuse cloud. That is not a plotting artefact and not
a port bug — it is the method measuring itself. Attribution mutates each atom through the
organic element set and averages the prediction changes; when a pair differs by exactly one
atom (`[*:1]C>>[*:1]O` and friends), that pair's own transformation is *one of the mutations
being averaged*. The two axes are then partly the same arithmetic, and they agree almost
exactly. Single-atom pairs therefore flatter the variable-part r². Python has the same
property — it is inherent to mutation-based attribution on single-cut MMPs, not to this port —
but the number should be read with it in mind.

Still open from the original plan: the MMP ridgeline chart's `target_diff` is
`target_2 − target_1`, the opposite sign to `delta_target` everywhere else. Both are correct
against their own Python sources; the sign difference is labelled in the UI rather than
unified, so neither diverges from Python.

### Phase 4c — attributions on demand ✅ done

Attribution was still the dominant cost of a run: 44s of 68s even spread across the pool. Worse,
nearly all of it was wasted. The gallery shows sixteen molecules at a time, and nobody pages
through seventy screens of them.

So nothing is attributed until something needs it. The gallery asks for the page it is about to
draw; the Δ-analytics panel asks for the molecules in matched pairs, and only when the user
clicks. Results are cached in memory and in IndexedDB, so a molecule is attributed once per job
and never again — reopening a job keeps everything already computed.

| | before | after |
|---|---|---|
| job completes | 68.1 s | **24.0 s** |
| first gallery page | (included) | 4.2 s calibration + 0.5 s |
| later page, uncached | — | **0.48 s** |
| later page, cached | — | **0.10 s** |
| Δ-analytics | (included) | 25 s, only when asked |

**The part that is not simply "compute it later."** Two quantities in the Python original are
properties of the whole dataset, not of one molecule: **σ**, the pooled standard deviation every
attribution is divided by, and **vmax**, the 70th percentile of each molecule's largest absolute
attribution, which sets the colour scale. Computing those lazily is impossible, and recomputing
them as molecules arrive would mean a molecule you already looked at silently changing colour
behind you.

Both are therefore estimated once from a **calibration sample** — every k-th molecule, so the
sample spans the dataset and is identical on every run — and then held fixed. Measured against
the old whole-dataset pass: **σ = 0.6459 from 139 molecules against 0.6426 from all 1109, 0.5%
apart.**

That 0.5% is the *entire* numerical difference, and it lands in exactly one reported number.
Every r² is a squared correlation and every sign accuracy is a threshold at zero, so both are
scale-invariant and come out bit-identical: training 0.62 / 0.75, test 0.82 / 0.89, sign accuracy
75.6% / 83.0% and 71.1% / 84.2%, all unchanged. The constant-term σ, which is an absolute
quantity, moves from 6.28 to 6.25. Stated plainly: σ and vmax are estimates now where they were
exact before, and nothing else changed.

Two things fell out of this. The delegation channel added for the parallel pass is **gone** —
it existed so a job worker could borrow the idle workers, and now that attribution is driven
from the main thread there is no one to borrow from, and it can use all four workers rather than
three. And the batch size is 4 rather than 24, because the latency that matters is one gallery
page: at 24 a page was a single batch on a single worker while the other three idled.

### Presentation: rules as molecules, split scatters, contour maps ✅ done

Three changes to how results are shown, none of them to what is computed.

**MMP rules are drawn, not spelled.** The ridgeline's y axis listed transformations as SMARTS
(`[*:1]C>>[*:1]O`). Each half is now depicted as a small molecule with an arrow between, at
78x26 so a hundred rules still fit down the left margin. The mapped wildcard `[*:1]` is reduced
to a bare `*`: the map number is the same on both halves once the rule is split, so it is pure
clutter. Fragments are cached by SMILES, because a dataset's rules reuse the same handful over
and over. The SMARTS survives as a tooltip, and as the fallback when a half will not parse.

**The train/test scatters are separated rather than colour-coded.** One plot per quantity with
test pairs in red was a poor way to show it: 38 red points were lost among 906, and the 282
pairs that straddle the split were drawn in the training colour while being excluded from every
statistic the panel reported. Now there are nine plots — three quantities by three populations
(both molecules in training, both held out, one either side) — each with its own r² and count.
`analyse()` gained a `mixed` group to make that possible; it was previously only counted.

The straddling pairs turn out to be worth looking at: r² 0.74 / 0.86 / 0.59, between the
training and test figures, which is roughly what one would hope for from pairs that are half
memorised and half not.

**A second way to draw attributions: `contour-map-render`.** The existing renderer, now called
`ball-render`, colours a disc on each atom — honest about where the numbers live, one per atom,
but it reads as isolated dots. The new one treats them as samples of a continuous field: a
Gaussian on each atom scaled by its value, summed on a grid, drawn as nested contour bands with
d3's marching squares. This is RDKit's similarity-map idea, done in the browser. The choice is a
dropdown in the gallery and is remembered.

Two things had to be got right:

- **Aligning the field with the drawing.** RDKit.js will not say where it put each atom, and the
  molblock is in molecule units. The drawing gives it away: every bond is emitted as
  `<path class='bond-3 atom-5 atom-6' d='M x,y L x,y'>`, and between two unlabelled atoms those
  endpoints *are* the atom centres in pixels. Least squares over those correspondences recovers
  the affine transform to **within 0.05 px**, once the second line of a double bond and any bond
  touching a labelled atom are excluded — the first by taking one path per bond id and rejecting
  outliers, the second by using only carbon-carbon bonds.
- **The sign of a contour.** d3's marching squares returns the region where the field is *at or
  above* a threshold. For the negative side that is the complement of the blob, so asking for
  -0.4 paints almost the whole canvas. The negative bands are generated from the negated field
  with positive thresholds instead. The first attempt did not do this and rendered every
  molecule on a solid dark background.

### Presentation: legibility, a gear, descriptor docs, hover cards ✅ done

**The contour drawing is now three explicit layers** — white background, contour field, molecule
on top — and the molecule is drawn twice: once as a slightly fattened white silhouette, then
normally. Order alone was not enough; over a saturated band the thin black bonds and the
coloured heteroatom labels lost contrast. The halo is what keeps the structure readable however
dark the field underneath gets.

**Contour is now the default** and the choice moved behind a gear beside the pagination. It is a
small, rarely-changed decision and did not earn a control sitting on screen permanently.

**Descriptors explain themselves.** The Feature Importance panel named things like `BCUT2D_MWHI`
and `PEOE_VSA6` without saying what they measure, which rather undermined the panel. Hovering a
row now shows a description: 159 of them read out of RDKit's own docstrings, 55 written here
from the family a descriptor belongs to (the `fr_*` counters, the VSA families, the Chi indices
— RDKit documents those only in its C++ source), 3 left undescribed. Generated by
`make descriptor_docs` into `src/shared/descriptor_docs.js`; the generated header says which
text came from where. RDKit's own docstrings turned out to be better than the family fallback
where they exist — `PEOE_VSA6` carries its actual charge bin, `-0.10 <= x < -0.05`.

**Hover cards everywhere they were missing.** The MMP ridgeline had always shown the molecules
behind a point, and it is the most useful thing in that chart: a dot at Δ = −2.1 means nothing
until you see which pair it is. The evaluation plot and the nine Δ-attribution scatters had the
same dots and no such affordance. That behaviour is now `src/ui/hovercard.js`, shared by all
four, with depictions cached by SMILES.

The evaluation points had to start carrying their molecule: the worker emitted only
`{experimental, predicted}`, so there was nothing to draw. Jobs run before that change still
work — the panel checks for the SMILES and simply does not attach a card when it is absent,
rather than showing an empty one.

### Phase 8a — a chemprop-style D-MPNN ✅ done

`src/shared/mpnn.js` is a port of the model `WISP/chemprop.py` builds: chemprop 2.2.0 with
every default left alone — `BondMessagePassing` (d_h 300, depth 3, ReLU), `MeanAggregation`,
`RegressionFFN` (300→300→1), batch norm on, MSE, Adam under chemprop's Noam-like schedule, an
80/20 split with the best-validation epoch kept. Shapes were read out of the installed package,
not recalled: `W_i` 300×86 without bias, `W_h` 300×300 without bias, `W_o` 300×372 with bias.

Messages live on directed bonds, and the message into `u→v` excludes what came back from `v` —
the reverse-edge subtraction that makes it a *directed* MPNN. Gradients are written by hand;
there is no autograd here, because the architecture is fixed and a tape would be more code and
slower.

**The architecture is exactly right.** Giving both implementations the same weights and the
same molecules, the forward pass agrees with chemprop to **2.6 × 10⁻⁸** — float32 round-off.
That check (`tests/mpnn-parity.html`, "network alone") is what pins the message recursion, the
reverse-edge subtraction, the readout, the aggregation and the batch norm. The backward pass is
checked against finite differences on every tensor, skipping the points where a step crosses a
ReLU kink and no derivative exists.

**The featurisation is not exactly right, and cannot be.** Three of chemprop's inputs are not
in RDKit.js's molecule JSON. Ring membership is recoverable from `atomRings`; the other two are
perceived:

| | agreement with RDKit |
|---|---|
| atomic number, degree, charge, hydrogens, mass, aromaticity, ring membership | exact |
| hybridization | **96.3%** |
| bond conjugation | **91.6%** |

Those feed a 3 × 10⁻³ difference in the output. The hybridization rule is the one
`gasteiger.js` already arrived at — steric number, then promotion to SP2 for a conjugated
lone-pair atom next to a carbon or aromatic neighbour. Two bugs found on the way: implicit
hydrogens were missing from the bond-order sum, which turned every methyl carbon into SP3D
(hybridization was 68% before that), and promotion was missing entirely.

**Trained weights will not match chemprop's**, and no amount of care would change that:
PyTorch's RNG cannot be reproduced in a browser, so the two never start from the same
initialisation. Only the architecture and the featurisation are checkable, and both are.

### The graph network in the model search ✅ done

The D-MPNN is now a candidate alongside the two tree models, scored the same way —
cross-validated MAE on the training split — and picked when it wins. Everything downstream
works unchanged: attribution mutates atoms and asks for predictions, and does not care what is
answering, so mutants pass through the graph network exactly as they passed through a tree. The
serialised network goes to the attribution workers the same way the trees do. Verified
end to end through a pool worker: correct per-atom counts, finite non-zero attributions.

**Settings differ from chemprop's, deliberately and only in size.** `d_h` is 128 rather than
300 and training runs 30 epochs rather than 50, with three cross-validation folds rather than
five. Everything structural is chemprop's — depth 3, bond messages, mean aggregation, batch
norm, Adam under the Noam-like schedule. Cost scales with the square of the width, and at
300/50/5 the search alone would take over half an hour per dataset. The checkbox in the sidebar
turns the whole candidate off; with it on, a delaney run goes from 24s to 125s.

#### Measured across endpoints

`tests/bench-endpoints.html` runs the real pipeline over each bundled regression dataset and
reports what the search found. Cross-validated MAE, lower is better, winner in bold:

| endpoint | molecules | GBT · RDK fingerprint | GBT · descriptors | D-MPNN · graph | winner's test r² |
|---|---|---|---|---|---|
| delaney (solubility) | 1109 | 0.771 | **0.556** | 0.581 | 0.894 |
| fxa (pKi) | 938 | **0.567** | 0.742 | 0.661 | 0.484 |

Two things stand out. The winner is **not the same family on both** — descriptors take
solubility, the fingerprint takes pKi — which is the case for searching rather than picking one
representation up front. And the graph network is **second on both**, never first: close on
delaney (0.581 against 0.556), clearly better than descriptors on fxa but behind the
fingerprint. At a fifth of chemprop's width and under half its training that is about what one
would expect, and it is the honest result of the size cut above rather than a statement about
D-MPNNs.

**crippen, logP and qm8 were not measured.** The sweep needs roughly half an hour of
uninterrupted compute and the browser pane only runs while it is being driven, so those three
did not finish. Open the page to run them:
`tests/bench-endpoints.html?cap=500&only=crippen,logP,qm8`.

**On cost.** Measured on this machine, chemprop's exact defaults cost
**4.0 s per epoch per 500 molecules** — about **445 s** for a 50-epoch run over delaney's 1109.
Python does 5-fold cross-validation on top of that, which would be over half an hour. Worse,
atom attribution calls the model ~82,000 times per run, and a D-MPNN at that price is not a
model you can attribute by mutation. That is why the width and the schedule are cut for the in-app
model rather than the model being left out. At d_h 64 an epoch is 0.26 s.

### Training the graph network across cores ✅ done

The D-MPNN ran on one thread. It now trains data-parallel across gradient
workers — the same arrangement as all-reduce on GPUs: the mini-batch is split,
every worker computes the gradient of its own shard against identical weights,
and the shards are averaged (weighted by size, so the result is the gradient of
the mean over the whole batch) before one optimiser step. The weights live in
one place, so replicas cannot drift.

**The measurements that said it was worth doing**, before any of it was written:

| | |
|---|---|
| compute per step (batch 64, d_h 128) | 124 ms |
| parameter set | 274 KB |
| round trip through a worker, copied | 0.38 ms |
| round trip, transferred | 0.03 ms |

Communication is a few percent of compute even at eight workers, so there was
nothing to be clever about. Graphs are sent once at init, never per step;
gradients come back as transferables.

Nested workers are supported, so the job worker owns its own training pool
rather than borrowing the attribution pool through the main thread.

**Measured speedup**, same data and settings, only the worker count changing:

| workers | shard | time | speedup | best validation loss |
|---|---|---|---|---|
| 1 (serial) | 64 | 2.00 s | — | 0.6786 |
| 2 | 32 | 1.21 s | 1.65x | 0.6708 |
| 4 | 16 | 0.86 s | 2.33x | 0.6744 |
| 8 | 8 | 0.73 s | **2.72x** | 0.6809 |

In the real pipeline, cross-validating the graph network on delaney went from
**90.7 s to 30.9 s**.

Scaling is sublinear and stops improving past four workers. Larger batches do
not help — 3.08x at batch 128, 2.85x at 256 — so it is not per-step overhead
but core throughput: this machine reports ten cores, and they are not equal.

**Accuracy is unaffected by the split.** On a fixed dataset the validation loss
is flat across shard sizes (the table above). This was worth checking carefully
because batch normalisation sees only a shard — the compromise PyTorch's
DataParallel makes, and the reason SyncBatchNorm exists. Synchronising it would
cost one extra round trip of 2x128 floats per step, which is affordable; it is
not done because the cost of not doing it did not show up.

**Two bugs found on the way, both invisible from the outside:**

- Workers were sent the **raw** targets while the model trains in standardised
  space, so the loss was measured against a scale the model never predicts in.
  The tell was that the result was *identical* for 2, 4 and 8 workers — a
  sharding effect would vary with shard size.
- The running variance kept for inference was the **average of the shards'
  variances**, which drops the spread between the shard means. By the law of
  total variance it is `Σ nᵢ(vᵢ + (mᵢ − M)²) / N`. Training looked perfectly
  healthy throughout, because training uses the batch statistics and never
  touches the running ones; only inference was wrong.

The test harness gained async support in the process. `test()` previously
called the function and recorded a pass if it did not throw — so an `async`
test that rejected was recorded as a pass, since the rejection arrives long
after the call returns. Verified by writing a deliberately failing async test
and watching it fail.

### Sizing the graph network by measurement ✅ done

The in-app D-MPNN was 128 wide over 30 epochs. It is now **64 wide over 45
epochs with a one-epoch warmup**, which on the same data takes half the time
for the same accuracy.

Scored on 900 delaney molecules with a fixed train/test split, mean test MAE
over matched seeds:

| configuration | mean MAE | sd | time | |
|---|---|---|---|---|
| d_h 128, 30 epochs (was) | 0.661 | 0.031 | 12.6 s | |
| **d_h 64, 45 epochs, warmup 1** | **0.664** | **0.017** | **6.3 s** | **2.0x** |
| d_h 96, 30 epochs | 0.662 | 0.023 | 7.9 s | dominated |
| d_h 64, 30 epochs | 0.678 | 0.021 | 4.1 s | 3.1x, slightly worse |
| d_h 64, 30 epochs, batch 32 | 0.803 | 0.024 | 4.4 s | much worse |
| d_h 128, depth 2 | 0.729 | — | 8.6 s | depth is not the lever |

Cost scales with the square of the width, so halving it pays for the extra
epochs with change to spare. In the pipeline, cross-validating the graph
network on delaney went from **30.9 s to 15.8 s** — and from 90.7 s before the
work across cores, so **5.7x** in total.

**The main thing this exercise taught is not to trust a single run.** Between
seed groups the *same* configuration swung from 0.637 to 0.686 — wider than
any difference between the configurations tried. Several apparent wins along
the way were that noise and nothing else:

- "d_h 64 matches the baseline" (0.650 against 0.642) — one seed each; over
  four matched seeds it is 0.678 against 0.647, genuinely worse.
- "Doubling the learning rate improves accuracy" (0.616 against 0.642) — on
  four seeds that configuration averages 0.695 with a spread of 0.192, the
  least stable thing tried.
- "A shorter warmup helps" (0.651 against 0.664) — on three fresh seeds the
  same configuration gives 0.678. It is kept because it does no harm, not
  because it was shown to help.

Everything in the table above is a mean over at least three seeds, and the two
configurations that matter were run on six matched seeds.

Two negative results worth keeping. **Depth is not a lever**: cutting the
message passing from 3 to 2 hops costs more accuracy (0.729) than halving the
width does, for less time. And **batch 32 collapses** (0.803), because the
batch is sharded across gradient workers and a 4-molecule shard is too small
for batch normalisation — the same shard-size effect that was invisible at 8.

### Phase 7 — Parity harness ✅ done

The fidelity claims above were each checkable before this, but only one page at a time, in five
layouts, with five shapes of result and the tolerance decision made five times. Now there is one
suite.

`tests/parity.html` runs every check in one pass: **86/86 across 6 suites**. It loads each suite
in its own frame, one at a time, and discards it — five of the six instantiate RDKit, and
keeping them all alive at once costs far more memory than the checking is worth. Each suite
still stands alone, and each publishes `window.__parity` in the same shape.

| suite | module | compares against | result |
|---|---|---|---|
| standardization | `standardize.js` | WISP's `Standardizer` | 200/200, tautomerization disabled |
| descriptors | `descriptors.js` | RDKit's `descList` | 178 exact of 196 implemented |
| matched pairs | `mmpdb.js` | the real `mmpdb 2.1` CLI | 163/163, none missing, none extra |
| attributions | `attribution.js` | `atom_attributor_vec` | element by element |
| Δ-analytics | `wisp.js` | `plotting_helper.py` | 45/45 |
| D-MPNN | `mpnn.js` | chemprop 2.2.0 | forward pass to 2.6e-8 |

**Tolerance is a property of the quantity, declared at the check** (`tests/parity-harness.js`):
`exact` for counts and set membership, `float` (1e-9) for double arithmetic a different
implementation reordered, `rounded` (1e-5) where RDKit.js has already rounded its own output to
about six significant figures. Where the port only approximates — the 18 charge-derived
descriptors — the harness scores a match *rate* against a floor rather than equality, so the
claim stays honest instead of being quietly widened into a tolerance. NaN equals NaN: Python
produces one for a genuinely undefined quantity, and reproducing that is correct.

`make fixtures` regenerates all four references from the Python environment
(`make fixtures WISP_ENV=/path/to/env` to point it elsewhere). The output is **deterministic** —
regenerating without changing the Python leaves the files byte-identical, which is what makes a
fixture diff meaningful.

**The harness was checked by breaking something.** A suite that cannot fail proves nothing, so
`std()` in `wisp.js` was changed from `ddof=0` to `ddof=1` — the kind of slip that is invisible
on inspection. The suite went to 73/76 and named the quantity and both values:
`training / constant sigma: js=4.484417989 py=4.428007970`. Reverted, and green again.

### Phase 8 — Stretch
Morgan bit-info + TreeSHAP; the fingerprint-ablation attributor; the remaining
model families; canonical tautomerization; a "bring your own model" replacement for the
`input()` + `globals()` prompt; D-MPNN. Each is independently droppable.

---

## 5. Open decisions

These shape the work and are worth settling early.

1. **Stock RDKit.js + TS gap-fill, or a custom RDKit MinimalLib WASM build?**
   **Resolved: stock RDKit.js.** A custom Emscripten build would expose MolStandardize, the
   Morgan bit-info map and `RWMol` — but of the five gaps in §3.2 it meaningfully helps only
   one, and that one measures small:
   - `RWMol` is already solved by the verified molblock round-trip, and a custom build would not
     avoid the re-sanitization cost that dominates it.
   - `SimilarityMaps` draws to an RDKit canvas, so it cannot give us the interactive hover/zoom
     that is a goal of this port — we need our own renderer either way.
   - The **descriptor gap is not a WASM gap at all**: `Chem.Descriptors.descList` is assembled in
     *Python* (`Fragments.py`'s SMARTS-based `fr_*` counts, `qed`, `BertzCT`, the VSA families),
     so no C++ build exposes it. Those are reimplementable in TS via `get_qmol` +
     `get_substruct_matches`.
   - The Morgan bit-info map is only needed for SHAP, which is disabled in the deployed app.
   - MolStandardize is the one real prize, and §7.1 measures it at **7% of molecules changed, 0
     duplicate-merge differences**.

   Against that: owning a fork of `minilib.cpp`, an Emscripten/Docker toolchain, a re-patch on
   every RDKit upgrade, a larger WASM payload, and cross-boundary debugging. Because this
   project does not use GitHub Actions, a custom build also means a local `make` target plus a
   committed binary artifact.

   Keep standardization behind a single `standardize(smiles) => string | null` interface so the
   decision stays cheap to revisit if a future dataset (tautomer-heavy, organometallic) makes
   fidelity bite.
2. **Fidelity target.** How close is close enough? Proposal in §6 — sign-level and
   ranking-level agreement, not numerical identity.
3. **Dataset ceiling in the browser.** Python caps at 5000 rows. Our measured budget (§7)
   suggests a browser cap nearer **1000–2000** for a full run, with atom attribution the
   binding constraint. Decide whether to lower the cap, make attribution opt-in (the
   `skip_aa` checkbox already exists), or stream results per chunk.
4. **Keep the GNN?** It is already off in production. Dropping it removes a very large
   dependency; keeping it means TF.js/ONNX or hand-rolled autodiff.
5. **Does the Python app stay?** Two options: retire the Tornado app once parity lands, or keep
   it as the "large dataset / full method set" path and ship the JS app as the default. This
   also decides whether CAPTCHA/login logic is deleted or preserved.

---

## 6. Fidelity policy

An honest port cannot promise identical numbers, so let us be explicit about what we do
promise.

### 6.1 Expected to match closely
Canonical SMILES, fingerprints (same RDKit code via WASM), substructure matches, MMP pair
enumeration, and every *derived* quantity given the same inputs: Δsums, r², sign accuracy,
colour scales.

### 6.2 Expected to differ — and why that is acceptable
- **Model fits.** Independent implementations of gradient boosting and random forests will not
  match sklearn to the last digit, and the hyperparameter search is stochastic. Since model
  selection is "lowest MAE wins", a different model may legitimately win on the same data.
- **The descriptor block** implements 196 of RDKit's 217 `descList` descriptors (178 exact,
  18 charge-derived agreeing on 93–97% of molecules; §3b–3c), so feature-importance labels and
  model selection may still differ slightly from Python.
- **Standardization** covers a subset of transforms until tautomer canonicalization lands.
- **Heatmap rendering** approximates RDKit's similarity-map contours with our own Gaussian
  field.

The claim we should be able to defend: **the port reaches the same scientific conclusions** —
the same attribution signs, the same variable-vs-whole-molecule r² ordering, comparable MMP
accuracy — on the bundled datasets. Phase 7 is how we check it, and the check is one page:
`tests/parity.html`, 86/86 across 6 suites.

### 6.3 Bugs found in the Python version, to fix rather than reproduce
- **Empty test-set MMP group → `ZeroDivisionError`.** Reproduced here: a 60-molecule run from
  `examples/delaney-processed.csv` crashed in `plot_MMP_correlations` because no MMP had both
  members in the test split. The port must guard empty, single-row, and zero-variance groups
  (r² is undefined, not zero).
- **`get_unmatched_atom_indices_from_mol`** can leave `best_match = None` and then call
  `set.update(None)` when several substructure matches exist but none has exactly one external
  bond.
- **Filename collision**: the regression parity plot and the classification confusion matrix
  are both written as `20-80-split-true-pred.png`.
- **Sign inconsistency**: `target_diff` in the MMP overview is `target_2 − target_1`, while
  `delta_target` in the analytics is `target_1 − target_2`.

---

## 7. Performance budget (measured)

A full `fast_run` regression pipeline on **398 molecules** (5284 heavy atoms, from
`examples/delaney-processed.csv`), Python, single process, Apple Silicon:

| Stage | Time |
|---|---|
| Standardization | 0.9 s |
| Model training (search + fit) | 33.4 s |
| **Atom attributions** (~58 000 predictions) | **125.3 s** |
| Heatmaps (399 PNGs) | 13.1 s |
| MMP creation (`mmpdb`) | 1.4 s |
| Predict on MMPs | 0.5 s |

Implications for the port:

- **Atom attribution is ~70% of the runtime** and scales as `heavy_atoms × 11` predictions. It
  is the thing to parallelize across workers and the thing to show progress for. Python does
  this single-threaded; a worker pool is our one structural advantage.
- Heatmaps at ~33 ms each are fine, and rendering them lazily per gallery page (16 at a time)
  removes them from the critical path entirely — the current app renders all 399 upfront.
- Model training is dominated by the hyperparameter search, which is embarrassingly parallel.
- MMP generation is cheap in `mmpdb`; our TS implementation needs to stay in that neighbourhood.

### 7.1 Standardization fidelity (measured)

Because MolStandardize is the one capability a custom WASM build would meaningfully add (§5.1),
its impact was measured directly: 300 molecules sampled (`random_state=7`) from each of six
bundled datasets, standardized three ways — as WISP configures it; without tautomer
canonicalization; and with `Normalizer`, `Reionizer` and `MetalDisconnector` also switched off.

| Dataset | n | changed by tautomer canon. | changed by the other three |
|---|---|---|---|
| `datasets/crippen.csv` | 300 | 25 (8%) | +0 |
| `datasets/logP.csv` | 300 | 25 (8%) | +0 |
| `datasets/ames.csv` | 300 | 9 (3%) | +0 |
| `examples/BBBP.csv` | 300 | 36 (12%) | +0 |
| `examples/delaney-processed.csv` | 300 | 17 (6%) | +0 |
| `datasets/qm8_subset.csv` | 300 | 17 (6%) | +0 |
| **total** | **1800** | **129 (7%)** | **+0** |

No standardization failures occurred in any set.

Two conclusions:

1. **`Normalizer`, `Reionizer` and `MetalDisconnector` are no-ops** on this data once
   `ChargeParent` has run — not one additional molecule differs. Do not spend effort on them.
2. **Tautomer canonicalization changes 7% of molecules but has no downstream consequence here.**
   Its only effects are via `smiles_std`: duplicate filtering and MMP constant keys. Comparing
   unique-value counts with and without it on `crippen`, `BBBP` and `ames` gives *identical*
   duplicate-group counts (1/1, 1/1, 0/0) — it selects a different but equivalent tautomer
   representative rather than merging distinct molecules.

Caveat worth retesting later: these are drug-like public sets. A tautomer-rich or
organometallic dataset could shift this, which is why the interface seam in §5.1 matters.

---

## 8. Local Python environment (reference implementation)

The Python version stays the reference for parity testing. `wisp_env.yml` is a conda
environment; it was created here with micromamba:

```bash
brew install micromamba
export MAMBA_ROOT_PREFIX=$HOME/micromamba
micromamba create -y -n wisp -f wisp_env.yml
```

**One fix is required.** The env pins `numba` and `llvmlite` via pip, and on macOS/arm64 the
pip `llvmlite` wheel links against an older `libc++` than conda-forge ships, so it fails with
`Symbol not found: __ZNKSt3__120__vector_base_commonILb1EE20__throw_length_errorEv`. `numba`
then fails to import, and so does `shap`. Install both from conda-forge instead:

```bash
micromamba install -y -n wisp -c conda-forge "numba==0.61.2" "llvmlite==0.44.0"
```

Verified working afterwards: `rdkit 2024.09.6`, `scikit-learn 1.6.1`, `pandas 2.2.3`,
`numpy 1.24.3`, `torch 2.7.1`, `chemprop 2.2.0`, `shap 0.47.2`, `numba 0.61.2`, `mmpdb 2.1`.

Running the pipeline needs the repo root on `PYTHONPATH` and the env's `bin` on `PATH` (the
`mmpdb` CLI is invoked via `subprocess`):

```bash
PYTHONPATH=$PWD PATH="$HOME/micromamba/envs/wisp/bin:$PATH" TQDM_DISABLE=True python your_script.py
```

The web app is `make run_app`, which serves on port 80 and therefore needs elevated
privileges — worth changing for local development.

---

## 9. Reference

The full behavioural specification of everything listed here — every stage, parameter, colour,
filename, edge case and route — is in **[FEATURES_TO_PORT.md](FEATURES_TO_PORT.md)**. That
document is the contract; this one is the plan.
