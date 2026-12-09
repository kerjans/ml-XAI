# The original Python + Flask WISP application.
#
# The JavaScript port is a separate project inside this repository, with its
# own Makefile, README and .gitignore: see app-js/.
run_app:
	python WISP/app/app.py

.PHONY: run_app
