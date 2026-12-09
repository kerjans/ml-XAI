/**
 * RDKit.js loader for the main thread.
 *
 * vendor/RDKit_minimal.js is already loaded by a <script> tag in index.html and
 * leaves `initRDKitModule` on window. We only have to instantiate it and point
 * it at the vendored .wasm — without `locateFile` Emscripten would look for the
 * wasm next to index.html instead of inside vendor/.
 *
 * The main thread uses RDKit for depiction only; all heavy chemistry happens in
 * the compute worker, which loads the same vendored files via importScripts.
 */

/** @type {Promise<any> | null} */
let pending = null;

/** @type {any} */
let instance = null;

const WASM_URL = new URL("../../vendor/RDKit_minimal.wasm", import.meta.url).href;

/**
 * Instantiate RDKit once and cache it.
 * @returns {Promise<any>} the RDKit module
 */
export function loadRDKit() {
    if (instance) return Promise.resolve(instance);
    if (pending) return pending;

    const init = /** @type {any} */ (globalThis).initRDKitModule;
    if (typeof init !== "function") {
        return Promise.reject(
            new Error(
                "initRDKitModule is not defined — vendor/RDKit_minimal.js did not load. " +
                    "Serve this directory over HTTP (see README) rather than opening the file directly."
            )
        );
    }

    pending = init({ locateFile: () => WASM_URL }).then((mod) => {
        instance = mod;
        pending = null;
        return mod;
    });
    return pending;
}

/** @returns {any} the already-loaded module, or null */
export function rdkit() {
    return instance;
}

/**
 * Render a SMILES string to an SVG string. Returns null if it will not parse.
 * @param {string} smiles
 * @param {{width?: number, height?: number}} [opts]
 * @returns {string | null}
 */
export function smilesToSvg(smiles, opts) {
    if (!instance || !smiles) return null;
    let mol = null;
    try {
        mol = instance.get_mol(smiles);
        if (!mol || !mol.is_valid()) return null;
        const w = (opts && opts.width) || 250;
        const h = (opts && opts.height) || 200;
        return mol.get_svg(w, h);
    } catch (err) {
        return null;
    } finally {
        if (mol && mol.delete) mol.delete();
    }
}
