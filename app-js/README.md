# WISP — JavaScript application

A client-side port of WISP: upload a dataset, train a model, compute atom-level
explanations, evaluate them against matched molecular pairs, and view every
result — entirely in the browser.

See [../ROADMAP_JS_PORT.md](../ROADMAP_JS_PORT.md) for the plan and
[../FEATURES_TO_PORT.md](../FEATURES_TO_PORT.md) for the behaviour being ported.

## Ground rules

- **No Node, no npm, no bundler, no transpiler.** Plain ES modules and plain
  JavaScript, served as static files.
- **No server-side logic.** Nothing is uploaded; the dataset is read with
  `FileReader` and processed in Web Workers in the same browser.
- **No runtime CDN requests.** RDKit.js and D3 are committed under `vendor/`
  with recorded checksums — see [vendor/VENDOR.md](vendor/VENDOR.md).

## Running it

ES modules, Web Workers and WebAssembly cannot be loaded from a `file://` URL,
so the directory has to be served over HTTP. Any static file server will do;
this one is just Python's, which the repo already depends on:

```bash
make serve_js
```

Then open <http://localhost:8000/>. To serve it by hand instead:

```bash
cd app-js && python3 -m http.server 8000
```

Deployment is a plain file copy — there is no build artifact to produce.

## Current state: phases 0–1 complete

**Real** (not mocked):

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
- A worker pool that instantiates one RDKit per worker.
- Jobs persisted in IndexedDB: dated ids, status, captured stdout/stderr,
  progress, and re-openable results.

**Mock**: the pipeline itself. `runJob` walks the real stage list over the real,
validated molecules and their real atom counts, then fabricates the numbers.
Every panel showing fabricated output says so in a yellow banner. Phases 2–6
replace the stage bodies one at a time.

## Tests

There is no test runner, because there is no Node. The tests are classic
scripts that run in the browser against the same files the app loads:

```bash
make serve_js   # or: cd app-js && python3 -m http.server 8000
```

then open <http://localhost:8000/tests/>. Results render in the page and are
also left on `window.__testResults` for programmatic checks. 44 tests currently
cover ingest and the worker protocol.

## Layout

```
index.html              shell markup; loads the vendored scripts
styles.css              ported from WISP/app/style.css
vendor/                 RDKit.js + D3, committed with checksums
tests/
  index.html            open in a browser to run the suites
  harness.js            ~60 line assertion harness
  ingest.tests.js       parsing, sniffing, inference, sampling, validation
  protocol.tests.js     worker contract and job id format
  fixtures/sample.sdf   8-record SDF for manual checks
src/
  main.js               wiring only
  shared/protocol.js    worker message contract (classic script, dual-loaded)
  shared/ingest.js      parsing, column inference, validation (dual-loaded)
  chem/rdkit.js         RDKit loader + depiction helper (main thread)
  state/db.js           IndexedDB wrapper, replaces the per-job working_dir
  state/jobs.js         job model
  workers/pool.js       worker pool, main-thread side
  workers/compute.worker.js   classic worker: parsing, sniffing, pipeline
  ui/shell.js           sidebar, tabs, overlay
  ui/upload.js          file input and column selectors
  ui/dataset.js         dataset preview, stats and warnings
  ui/joblist.js         job list panel
  ui/panels.js          Models, Evaluation, Feature Importance, WISP
  ui/mmp.js             MMP ridgeline (ported from ui.js)
  ui/heatmaps.js        atom contribution gallery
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
