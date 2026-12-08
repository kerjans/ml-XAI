# Vendored dependencies

These files are committed deliberately. The app has **no package manager, no
build step and no runtime CDN requests** — everything it loads comes from this
directory, so the dependency set is auditable, pinned, and works offline.

Committing third-party code also means redistributing it, so the licence text
for each dependency is committed alongside it. Both licences are permissive and
both require only that the notice travels with the code.

| File | Upstream | Version | Licence | SHA-256 |
|---|---|---|---|---|
| `RDKit_minimal.js` | [`@rdkit/rdkit`](https://github.com/rdkit/rdkit-js) | 2025.3.4-1.0.0 | BSD-3-Clause | `58d3c996ade7e0b0137d4f9363ff6c204b545689428fa0898eeaed579ef788d9` |
| `RDKit_minimal.wasm` | [`@rdkit/rdkit`](https://github.com/rdkit/rdkit-js) | 2025.3.4-1.0.0 | BSD-3-Clause | `e0967d44fed59e44a2d07bfc08f3a86821c54a14c95bb7e6e392fe867333b8c8` |
| `d3.v7.min.js` | [`d3`](https://github.com/d3/d3) (`dist/d3.min.js`) | 7.9.0 | ISC | `f2094bbf6141b359722c4fe454eb6c4b0f0e42cc10cc7af921fc158fceb86539` |

Both RDKit checksums match the hashes jsDelivr publishes for the files inside
that package version, so what is committed here is byte-identical to the
released artifact.

Verify at any time:

```bash
make check_vendor      # or: shasum -a 256 app-js/vendor/*
```

## Attribution

**RDKit.js** — Copyright (c) 2021-2022, Valence Discovery Inc., Greg Landrum,
Paolo Tosco, and other RDKit contributors. Licensed under BSD-3-Clause; the
full text is in [`RDKit_minimal.LICENSE.txt`](RDKit_minimal.LICENSE.txt).
BSD-3-Clause asks that redistributions in **binary** form — which
`RDKit_minimal.wasm` is — reproduce the copyright notice, the conditions and
the disclaimer "in the documentation and/or other materials provided with the
distribution". That is what this file and the committed licence text are for.

**D3** — Copyright 2010-2023 Mike Bostock. Licensed under ISC; the full text is
in [`d3.v7.LICENSE.txt`](d3.v7.LICENSE.txt). The minified bundle carries only
the copyright line in its banner, not the permission notice, so the licence
file is required for the notice to be complete.

## Third-party code inside the RDKit WASM

`RDKit_minimal.wasm` is a compiled build, so it contains more than RDKit's own
source. Checking the binary for the libraries RDKit can link against:

| Component | Present | Notes |
|---|---|---|
| InChI | yes | `get_inchi` / `get_inchikey_for_inchi` are exposed; the binary contains InChI strings |
| coordgen | yes | Schrödinger's coordinate generator, BSD-3-Clause |
| maeparser | no | |
| Avalon tools | no | |
| freesasa | no | |

The upstream npm package ships a single `LICENSE` file, covering RDKit itself.
The InChI library is distributed under the IUPAC/InChI-Trust licence rather
than BSD, and its exact terms vary by InChI version. **If this app is
distributed publicly, confirm whether an additional InChI notice is required**
and, if so, add it here. That question is about the upstream build, not about
anything this repository does to it — we redistribute the file unmodified.

A practical alternative, if the notice question is unwelcome: RDKit's MinimalLib
can be built without InChI support, at the cost of `get_inchi`. The app does not
use InChI.

## How they are loaded

Both are classic scripts, which is why the compute worker is a classic worker
(`importScripts` cannot be used from an ES module worker):

- `d3.v7.min.js` — UMD, exposes the global `d3`.
- `RDKit_minimal.js` — Emscripten UMD, exposes the global `initRDKitModule`.
  It is instantiated with `locateFile` pointing at `RDKit_minimal.wasm` in this
  directory; without that it would look for the wasm next to `index.html`.

## Updating

1. Download the new file from the upstream release.
2. Download its `LICENSE` too, in case the terms or copyright years changed.
3. Record the new version and `shasum -a 256` output in the table above.
4. Re-check the third-party table above against the new binary.
5. Re-run the browser checks — the RDKit API surface is not stable across
   versions, and the shipped TypeScript typings under-report it (see
   `ROADMAP_JS_PORT.md` §3), so verify against the runtime rather than the docs.
