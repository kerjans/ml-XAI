# Vendored dependencies

These files are committed deliberately. The app has **no package manager, no
build step and no runtime CDN requests** — everything it loads comes from this
directory, so the dependency set is auditable, pinned, and works offline.

| File | Upstream | Version | SHA-256 |
|---|---|---|---|
| `RDKit_minimal.js` | `@rdkit/rdkit` | 2025.3.4-1.0.0 | `58d3c996ade7e0b0137d4f9363ff6c204b545689428fa0898eeaed579ef788d9` |
| `RDKit_minimal.wasm` | `@rdkit/rdkit` | 2025.3.4-1.0.0 | `e0967d44fed59e44a2d07bfc08f3a86821c54a14c95bb7e6e392fe867333b8c8` |
| `d3.v7.min.js` | `d3` (`dist/d3.min.js`) | 7.9.0 | `f2094bbf6141b359722c4fe454eb6c4b0f0e42cc10cc7af921fc158fceb86539` |

Both RDKit checksums match the hashes jsDelivr publishes for the files inside
that package version, so what is committed here is byte-identical to the
released artifact.

Verify at any time:

```bash
shasum -a 256 app-js/vendor/*
```

## How they are loaded

Both are classic scripts, which is why the compute worker is a classic worker
(`importScripts` cannot be used from an ES module worker):

- `d3.v7.min.js` — UMD, exposes the global `d3`.
- `RDKit_minimal.js` — Emscripten UMD, exposes the global `initRDKitModule`.
  It is instantiated with `locateFile` pointing at `RDKit_minimal.wasm` in this
  directory; without that it would look for the wasm next to `index.html`.

## Updating

1. Download the new file from the upstream release.
2. Record the new version and `shasum -a 256` output in the table above.
3. Re-run the browser checks — the RDKit API surface is not stable across
   versions, and the shipped TypeScript typings under-report it (see
   `ROADMAP_JS_PORT.md` §3), so verify against the runtime rather than the docs.
