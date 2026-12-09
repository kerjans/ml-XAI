# WISP — JavaScript application

A client-side port of WISP: upload a dataset, train a model, compute atom-level
explanations, evaluate them against matched molecular pairs, and view every
result — entirely in the browser.

See [ROADMAP.md](ROADMAP.md) for the plan and
[FEATURES_TO_PORT.md](FEATURES_TO_PORT.md) for the behaviour being ported.

## Ground rules

- **No Node, no npm, no bundler, no transpiler.** Plain ES modules and plain
  JavaScript, served as static files.
- **No server-side logic.** Nothing is uploaded; the dataset is read with
  `FileReader` and processed in Web Workers in the same browser.
- **No runtime CDN requests.** RDKit.js and D3 are committed under `vendor/`
  with recorded checksums and their licence texts — see
  [vendor/VENDOR.md](vendor/VENDOR.md).

## Third-party licences

Vendoring means redistributing, so each dependency's licence travels with it:

- **RDKit.js** — BSD-3-Clause, © 2021-2022 Valence Discovery Inc., Greg
  Landrum, Paolo Tosco and other RDKit contributors
  ([text](vendor/RDKit_minimal.LICENSE.txt)).
- **D3** — ISC, © 2010-2023 Mike Bostock ([text](vendor/d3.v7.LICENSE.txt)).
- **InChI** — MIT, © 2024 InChI Project ([text](vendor/InChI.LICENSE.txt)).
  Compiled into the RDKit WASM rather than shipped separately; the binary
  reports version 1.07.3, which is after InChI's 2024 move from the
  IUPAC/InChI-Trust licence to MIT.

All three are permissive, with no copyleft obligation, and all three are
satisfied by keeping those notices alongside the files — which is what
`vendor/*.LICENSE.txt` is for. The app can be deployed publicly, GitHub Pages
included. See [vendor/VENDOR.md](vendor/VENDOR.md) for how each was verified.

Note that this repository itself has no `LICENSE` file, which is a separate
question from the vendored dependencies.

## Running it

ES modules, Web Workers and WebAssembly cannot be loaded from a `file://` URL,
so the directory has to be served over HTTP. Any static file server will do;
this one is just Python's, which the repo already depends on:

```bash
make serve
```

Then open <http://localhost:8000/>. To serve it by hand instead:

```bash
python3 serve.py
```

Deployment is a plain file copy — there is no build artifact to produce.

## Current state: phases 0–6 complete — nothing is mocked

Every stage of the pipeline now computes a real result:

- The app shell: collapsible sidebar, eight tabs, log/error modal.
- Drag-and-drop or click upload of **CSV, TSV, semicolon-CSV and SDF**.
- **Ingest** (`src/shared/ingest.js`): delimiter sniffing, RFC-4180 quoting,
  CRLF, BOM, blank and short rows, duplicate/blank header names; SDF records
  with data fields and the title line; whole-dataset validation; seeded
  downsampling at the Python 5000-row cap.
- **Column inference** — candidate SMILES columns are found by actually parsing
  sample values with RDKit; numeric columns and the `smi`-name and last-numeric
  defaults follow the Python behaviour.
- **Dataset panel** — the preview the Python UI had a `TODO` for: parsed format
  and row count, how many SMILES parse, how many targets are numeric, how many
  rows are actually usable, inferred task type, warnings for dropped rows and
  downsampling, rendered molecules, and a preview table with the chosen SMILES
  and target columns highlighted. Changing a column re-validates the whole file.
- **Standardization** (`src/shared/standardize.js`): largest fragment, selective
  uncharging, isotope stripping, stereo removal — verified to match Python
  exactly on 200 molecules, and to produce the same 1109 retained rows as
  Python on all 1128 of delaney. Canonical tautomerization is not implemented;
  it was measured to change 7% of molecules but collapse zero duplicates.
- **Duplicate filtering** with the Python rule: a group that agrees collapses
  to one row, a group that disagrees is dropped entirely.
- **Feature blocks** (`src/shared/features.js`): Morgan 2048/r2, RDK
  `maxPath=7`, MACCS 167, and the descriptor block.
- **Descriptors** (`src/shared/descriptors.js`, `src/shared/gasteiger.js`):
  196 of RDKit's 217 `descList` descriptors, 178 of them matching RDKit
  exactly and the 18 charge-derived ones agreeing on 93-97% of molecules —
  the 85 `fr_*` fragment counts, the SlogP/SMR/EState/PEOE VSA families,
  the Chi connectivity indices, the EState extremes and Gasteiger partial
  charges. RDKit.js alone exposes 43.
- **Matched molecular pairs** (`src/shared/mmpdb.js`): a single-file port of
  mmpdb 2.1's single-cut fragmentation and indexing, including stereocentre
  up-enumeration and hydrogen substitution. Verified to produce **exactly** the
  same 163 pairs as the real `mmpdb` CLI on 405 molecules. Also resolves each
  pair's variable and constant atom indices.
- **Model training** (`src/shared/ml.js`, `src/shared/trees.js`): binning,
  histogram trees, random forest, histogram gradient boosting, cross
  validation, successive-halving search, the full metric set and permutation
  importance — all hand-written, no dependencies.
- A worker pool that instantiates one RDKit per worker.
- Jobs persisted in IndexedDB: dated ids, status, captured stdout/stderr,
  progress, and re-openable results.

- **Δ-attribution analytics** (`src/shared/wisp.js`): the question the tool
  exists to answer. For every matched pair it sums the attributions over the
  whole molecule, over the atoms that differ, and over the atoms the two
  share, then correlates each against the change the model predicts and
  against the measured change. **45/45 exact parity** with the Python
  functions, per-pair deltas and histogram bins included. On delaney the
  variable part reaches r² 0.75 on the training pairs and 0.89 on the test
  pairs, with sign accuracy above 83% on both — though single-atom pairs
  flatter that figure, for a reason the roadmap's phase 6 section explains.

Nothing is mocked any more. The banner machinery that marked fabricated
output has been removed along with the last of it.

### Attributions are computed while you look, not up front

Attributing one molecule means mutating every atom through the organic element
set and asking the model what changes — about eleven predictions per heavy
atom. Doing that for a whole dataset took 44 of a 68-second run, and nearly all
of it was wasted: the gallery shows sixteen molecules at a time and nobody
pages through seventy screens.

So `src/state/attributions.js` computes them on demand. A job finishes in
**24 s**; the gallery attributes the page it is about to draw (**0.48 s** cold,
**0.10 s** once cached); the Δ-analytics panel attributes the molecules in
matched pairs only when you click the button, and says first how many that is.
Everything computed is cached in IndexedDB, so a molecule is attributed once
per job and reopening the job costs nothing.

The catch, stated plainly: σ (the pooled standard deviation every attribution
is divided by) and vmax (the colour scale) are properties of the *whole*
dataset. Computing them lazily is impossible, and recomputing them as molecules
arrive would make tiles you already looked at change colour. Both are therefore
estimated once from a calibration sample of every k-th molecule — 4.2 s — and
then held fixed. Measured against the old whole-dataset pass, **σ is 0.6459
from 139 molecules against 0.6426 from all 1109**: 0.5% apart.

That 0.5% is the only numerical difference, and it reaches exactly one reported
number. Every r² is a squared correlation and every sign accuracy is a
threshold at zero, so both are scale-invariant and unchanged; the constant-term
σ moves from 6.28 to 6.25.

## Tests

There is no test runner, because there is no Node. The tests are classic
scripts that run in the browser against the same files the app loads:

```bash
make serve   # or: python3 serve.py
```

`serve.py` is a plain static server that disables caching. That matters in
development: ES modules, classic workers and `importScripts` all sit behind
the browser cache, so an edited file can keep running its old version with no
visible sign. A deployed copy needs no server of its own — it is a file copy
to any static host.

- <http://localhost:8000/tests/> — **292 unit tests** over ingest, the worker
  protocol, molblock editing, standardization, featurization, descriptors,
  Gasteiger charges, mmpdb, the models, attributions and the Δ-analytics. No
  RDKit: the modules take injected callbacks, so the suite is instant and
  deterministic. Results land on `window.__testResults`.
- <http://localhost:8000/tests/parity.html> — **the parity suite**: every
  check against Python in one pass, currently **86/86 across 6 suites**. This
  is the page to open. It runs each suite in its own frame, one at a time,
  discarding each when it is done — four of the five load their own RDKit
  WebAssembly instance and keeping them all alive would cost far more memory
  than the checking is worth. Results land on `window.__paritySuite`.

  Each suite also stands alone, and each publishes `window.__parity` in the
  same shape:

  | suite | module | compares against |
  | --- | --- | --- |
  | [standardize-parity.html](tests/standardize-parity.html) | `standardize.js` | WISP's `Standardizer`, 200/200 with tautomerization disabled |
  | [descriptor-parity.html](tests/descriptor-parity.html) | `descriptors.js` | RDKit's `descList`, 178 exact of 196 implemented |
  | [mmp-parity.html](tests/mmp-parity.html) | `mmpdb.js` | the real `mmpdb 2.1` CLI, 163/163 pairs |
  | [attribution-parity.html](tests/attribution-parity.html) | `attribution.js` | `atom_attributor_vec`, element by element |
  | [wisp-parity.html](tests/wisp-parity.html) | `wisp.js` | `plotting_helper.py`, 45/45 |
  | [mpnn-parity.html](tests/mpnn-parity.html) | `mpnn.js` | chemprop 2.2.0, forward pass to 2.6e-8 |

- <http://localhost:8000/tests/bench-models.html> — model backend benchmark
  (Pyodide vs hand-written JS). The only page that touches a CDN.

The suites score through `tests/parity-harness.js`, which owns the tolerances
so the same judgement is not made five times in five places: `exact` for
counts and set membership, `float` (1e-9) for reordered double arithmetic,
`rounded` (1e-5) where RDKit.js has already rounded its own output to about
six significant figures. A quantity the port knowingly only approximates —
the 18 charge-derived descriptors — is scored as a match *rate* with a floor,
not as equality, so the claim stays honest.

### Regenerating the fixtures

The fixtures are committed, so this is only needed after changing something
the Python side computes:

```bash
make fixtures
```

That runs all four reference scripts against the `wisp` environment. Point it
elsewhere with `make fixtures WISP_ENV=/path/to/env`. The output is
deterministic: regenerating without changing the Python leaves the files
byte-identical.

The descriptor *tables* (fragment SMARTS, Crippen patterns, VSA bins, Bondi
radii) are generated too, and `src/shared/descriptor_data.js` should never be
hand-edited:

```bash
make descriptor_data
```

## Layout

```
index.html              shell markup; loads the vendored scripts
styles.css              ported from WISP/app/style.css
serve.py                static server with caching disabled
vendor/                 RDKit.js + D3, committed with checksums
tests/
  index.html            open in a browser to run the unit suites
  harness.js            ~60 line assertion harness
  *.tests.js            one suite per shared module
  parity.html           THE PARITY SUITE: runs every check below in one pass
  parity-harness.js     shared scoring, tolerances and result contract
  parity.css            shared styling for the parity pages
  standardize-parity.html   standardize.js vs WISP's Standardizer
  descriptor-parity.html    descriptors.js vs RDKit's descList
  mmp-parity.html           mmpdb.js vs the real mmpdb 2.1 CLI
  attribution-parity.html   attribution.js vs atom_attributor_vec
  wisp-parity.html          wisp.js vs plotting_helper.py
  bench-models.html     Pyodide vs hand-written JS (touches a CDN)
  fixtures/             SDF sample, Python references, and their generators
src/
  main.js               wiring only
  shared/protocol.js    worker message contract (classic script, dual-loaded)
  shared/ingest.js      parsing, column inference, validation (dual-loaded)
  shared/molblock.js    V2000 parse/edit/serialise — RDKit.js has no RWMol
  shared/standardize.js standardization subset + duplicate filtering
  shared/features.js    Morgan / RDK / MACCS / descriptor blocks
  shared/descriptors.js RDKit's descList, ported
  shared/descriptor_data.js  GENERATED tables; do not edit
  shared/descriptor_docs.js  GENERATED descriptions; do not edit
  shared/gasteiger.js   Gasteiger-Marsili partial charges
  shared/mmpdb.js       matched molecular pairs: all of mmpdb, in one file
  shared/ml.js          matrices, splits, metrics, search, importance
  shared/trees.js       histogram trees, forest, gradient boosting
  shared/attribution.js mutation-based atom attributions
  shared/wisp.js        the delta-attribution analytics
  shared/mpnn.js        chemprop-style D-MPNN, a candidate in the model search
  chem/rdkit.js         RDKit loader + depiction helper (main thread)
  state/attributions.js on-demand attributions + the calibrated colour scale
  state/db.js           IndexedDB wrapper, replaces the per-job working_dir
  state/jobs.js         job model
  workers/pool.js       worker pool, main-thread side
  workers/compute.worker.js   classic worker: adapters and stage sequencing
  workers/grad.worker.js      gradient shard for data-parallel GNN training
  ui/shell.js           sidebar, tabs, overlay
  ui/upload.js          file input and column selectors
  ui/dataset.js         dataset preview, stats and warnings
  ui/joblist.js         job list panel
  ui/panels.js          Models, Evaluation, Feature Importance, WISP
  ui/mmp.js             MMP ridgeline; rules drawn as molecules
  ui/contour.js         contour-map rendering of attributions
  ui/hovercard.js       the shared hover card, used by four panels
  ui/heatmaps.js        atom contribution gallery (ball / contour renderers)
```

## Conventions

- Plain JavaScript with JSDoc annotations — editors get type checking without a
  compiler in the loop.
- `src/shared/protocol.js` is the single source of truth for worker messages. It
  is a classic script on purpose: `index.html` loads it with a `<script>` tag
  and the worker loads the same file with `importScripts`, so the two sides
  cannot drift without a build step.
- Anything fabricated is labelled in the UI. No fake number should ever be able
  to pass for a real result.
