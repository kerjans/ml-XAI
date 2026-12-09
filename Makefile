run_app:
	python WISP/app/app.py

# Serve the client-side JavaScript app (app-js/) as static files.
# ES modules, Web Workers and WebAssembly cannot load from a file:// URL, so a
# plain HTTP file server is required. No Node, no bundler, no build step.
serve_js:
	cd app-js && python3 serve.py

# Verify the committed vendored dependencies against vendor/VENDOR.md.
check_vendor:
	shasum -a 256 app-js/vendor/RDKit_minimal.js app-js/vendor/RDKit_minimal.wasm app-js/vendor/d3.v7.min.js

# The Python environment the reference fixtures are generated from. It needs
# RDKit, scikit-learn and the real mmpdb CLI, which the browser tests compare
# against; see wisp_env.yml. Override on the command line if yours lives
# elsewhere: make fixtures WISP_ENV=/path/to/env
WISP_ENV ?= $(HOME)/micromamba/envs/wisp
FIXTURE_ENV = PATH="$(WISP_ENV)/bin:$$PATH" PYTHONPATH=$(CURDIR)
FIXTURES = app-js/tests/fixtures

# Regenerate every parity fixture from the Python implementation.
#
# Run this after changing anything on the Python side that the browser suites
# compare against, then reload tests/parity.html. The fixtures are committed,
# so this is not needed just to run the tests.
fixtures: fixture_standardize fixture_descriptors fixture_mmp fixture_wisp
	@echo
	@echo "All fixtures regenerated. Reload app-js/tests/parity.html to check them."

fixture_standardize:
	$(FIXTURE_ENV) python $(FIXTURES)/make_reference.py

fixture_descriptors:
	$(FIXTURE_ENV) python $(FIXTURES)/make_descriptor_reference.py

fixture_mmp:
	$(FIXTURE_ENV) python $(FIXTURES)/make_mmp_reference.py

fixture_wisp:
	$(FIXTURE_ENV) python $(FIXTURES)/make_wisp_reference.py

# The generated descriptor tables that ship with the app (not a test fixture):
# SMARTS patterns and VSA bin edges lifted from RDKit into
# app-js/src/shared/descriptor_data.js.
descriptor_data:
	$(FIXTURE_ENV) python $(FIXTURES)/make_descriptor_data.py

.PHONY: run_app serve_js check_vendor fixtures descriptor_data \
	fixture_standardize fixture_descriptors fixture_mmp fixture_wisp
