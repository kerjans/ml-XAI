run_app:
	python WISP/app/app.py

# Serve the client-side JavaScript app (app-js/) as static files.
# ES modules, Web Workers and WebAssembly cannot load from a file:// URL, so a
# plain HTTP file server is required. No Node, no bundler, no build step.
serve_js:
	cd app-js && python3 -m http.server 8000

# Verify the committed vendored dependencies against vendor/VENDOR.md.
check_vendor:
	shasum -a 256 app-js/vendor/RDKit_minimal.js app-js/vendor/RDKit_minimal.wasm app-js/vendor/d3.v7.min.js

.PHONY: run_app serve_js check_vendor
