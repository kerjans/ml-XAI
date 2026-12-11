#!/usr/bin/env python3
"""Static file server for the WISP JavaScript app.

Python's plain `http.server` lets the browser cache aggressively, which is
wrong for development: ES modules, classic workers and `importScripts` all sit
behind that cache, so an edited file can keep running its old version with no
visible sign. That cost real debugging time more than once — a stale
`protocol.js` once left a worker silently answering no messages at all.

This serves the same files with caching switched off, and with the few headers
a WebAssembly app wants.

    python3 serve.py            # serve this directory on :8000
    python3 serve.py ..         # serve the repository root instead
    python3 serve.py . 8080     # pick a port

Nothing here is Node, and nothing here is required in production: a deployed
copy is a plain file copy to any static host.
"""

import os
import sys
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer

DEFAULT_PORT = 8000


class NoCacheHandler(SimpleHTTPRequestHandler):
    """Serve files, but never let the browser hold on to them."""

    def end_headers(self):
        self.send_header("Cache-Control", "no-store, no-cache, must-revalidate, max-age=0")
        self.send_header("Pragma", "no-cache")
        self.send_header("Expires", "0")
        super().end_headers()

    def log_message(self, fmt, *args):
        # The default logs every request, which buries anything useful.
        if "404" in (fmt % args):
            super().log_message(fmt, *args)

    def guess_type(self, path):
        # Some Python builds do not know these, and a wrong type stops the
        # module or the wasm from loading at all.
        if path.endswith(".mjs") or path.endswith(".js"):
            return "text/javascript"
        if path.endswith(".wasm"):
            return "application/wasm"
        return super().guess_type(path)


def main() -> None:
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    port = int(sys.argv[2]) if len(sys.argv) > 2 else DEFAULT_PORT
    root = os.path.abspath(root)

    handler = partial(NoCacheHandler, directory=root)
    server = ThreadingHTTPServer(("127.0.0.1", port), handler)

    print(f"serving {root} on http://localhost:{port}/  (caching disabled)")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nstopped")


if __name__ == "__main__":
    main()
