# WISP JS — a self-contained project inside the WISP repository.
#
# The JavaScript port needs no build step and no Node: these targets only
# serve files and regenerate the Python-derived fixtures. Run them from this
# directory (app-js/).

# Serve the app as static files.
#
# ES modules, Web Workers and WebAssembly cannot load from a file:// URL, so
# an HTTP server is required even though nothing is compiled. serve.py also
# disables caching, which matters in development: an edited module otherwise
# keeps running its old version with no visible sign.
serve:
	python3 serve.py

# Serve from the repository root instead, so the test pages can also reach
# examples/ and datasets/.
serve_repo:
	python3 serve.py .. 8000

# Verify the committed vendored dependencies against vendor/VENDOR.md.
check_vendor:
	shasum -a 256 vendor/RDKit_minimal.js vendor/RDKit_minimal.wasm vendor/d3.v7.min.js

# The Python environment the reference fixtures are generated from. It needs
# RDKit, scikit-learn and the real mmpdb CLI, which the browser suites compare
# against; see ../wisp_env.yml. Override on the command line if yours lives
# elsewhere: make fixtures WISP_ENV=/path/to/env
WISP_ENV ?= $(HOME)/micromamba/envs/wisp
REPO_ROOT = $(CURDIR)/..
FIXTURE_ENV = PATH="$(WISP_ENV)/bin:$$PATH" PYTHONPATH=$(REPO_ROOT)
FIXTURES = tests/fixtures

# Regenerate every parity fixture from the Python implementation.
#
# Run this after changing anything on the Python side that the browser suites
# compare against, then reload tests/parity.html. The fixtures are committed,
# so this is not needed just to run the tests.
fixtures: fixture_standardize fixture_descriptors fixture_mmp fixture_wisp
	@echo
	@echo "All fixtures regenerated. Reload tests/parity.html to check them."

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
# src/shared/descriptor_data.js.
descriptor_data:
	$(FIXTURE_ENV) python $(FIXTURES)/make_descriptor_data.py

# Descriptor descriptions for the Feature Importance tooltips, read out of the
# installed RDKit. Also generated; see src/shared/descriptor_docs.js.
descriptor_docs:
	$(FIXTURE_ENV) python $(FIXTURES)/make_descriptor_docs.py

# Weights and forward-pass output from a real chemprop MPNN, which is what
# pins the D-MPNN port's architecture. Not part of `fixtures`: it is large and
# only matters when the network changes.
mpnn_reference:
	$(FIXTURE_ENV) python $(FIXTURES)/make_mpnn_reference.py

.PHONY: serve serve_repo check_vendor fixtures descriptor_data descriptor_docs mpnn_reference \
	fixture_standardize fixture_descriptors fixture_mmp fixture_wisp
