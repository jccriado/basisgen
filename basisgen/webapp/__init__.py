"""The BasisGen web app: define an EFT in a browser, build its bases and
matching problems, look at the operators and export them.

It is a static site: BasisGen itself runs in the browser, in Pyodide (a
Python for WebAssembly, loaded from a CDN, cdn.jsdelivr.net, with SymPy
and, for the 4D bases, NumPy; KaTeX too). Served here, it still loads
them from the CDN, and runs BasisGen in Pyodide, not in this Python. The site is the page (`static/`: HTML, CSS and JavaScript,
no build step) and `basisgen.zip`, the `basisgen` package that the page
installs in Pyodide.

    python -m basisgen.webapp                 # serve it here and open it
    python -m basisgen.webapp --build DIR     # write it to DIR, to host it

The page has two views:

- **Define**: the gauge group (its simple factors and the number of U(1)
  factors) and the fields (Lorentz type, gauge irrep (a common one by
  name, as the 3 or the adjoint, or by its Dynkin labels), charges,
  flavors, real or complex, heavy and mass), with presets, a check of
  every entry,
  the equivalent Python script, and the methods of `basisgen.EFT` with
  their options: `green_basis`, `green_basis_4D`, `on_shell_basis`,
  `counterterm_basis`, `invariants` and `matching_problem`.
- **Results**: every result of the page, its counts by dimension and by
  class, its operators (typeset with KaTeX, or as text, with their flavor
  symmetries, hermiticity and 4D relations), the parameters and edits of
  a matching problem, the Python code of the call, and the exports to
  text, LaTeX, JSON and FeynRules.

The Python side is `api.py` (what the page calls), `spec.py` (the theory
of the page as an `EFT` and a Python script), `methods.py` (the methods
and their options) and `views.py` (what the page shows of a result, and
its exports).
"""

import argparse
import errno
import functools
import http.server
import importlib.metadata
import io
import pathlib
import shutil
import socket
import sys
import threading
import webbrowser
import zipfile

STATIC = pathlib.Path(__file__).resolve().parent / "static"
PACKAGE = STATIC.parent.parent


def _version():
    try:
        return importlib.metadata.version("basisgen")
    except importlib.metadata.PackageNotFoundError:
        return "0+unknown"


def package_zip() -> bytes:
    """A zip of the `basisgen` package (its modules and data, not the
    page), with the metadata that gives its version, for Pyodide."""
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(PACKAGE.rglob("*")):
            relative = path.relative_to(PACKAGE.parent)
            if (not path.is_file() or "__pycache__" in path.parts or STATIC in path.parents
                    or path.suffix not in (".py", ".json")):
                continue
            archive.write(path, relative.as_posix())
        archive.writestr(
            "basisgen-{}.dist-info/METADATA".format(_version()),
            "Metadata-Version: 2.1\nName: basisgen\nVersion: {}\n".format(_version()),
        )
    return buffer.getvalue()


def build(directory) -> pathlib.Path:
    """Write the site to `directory`: the page and `basisgen.zip`."""
    directory = pathlib.Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    for path in STATIC.iterdir():
        if path.is_file():
            shutil.copyfile(path, directory / path.name)
    (directory / "basisgen.zip").write_bytes(package_zip())
    return directory


class _Handler(http.server.SimpleHTTPRequestHandler):
    """The files of `static/`, and `basisgen.zip` made from this
    package when the server starts."""

    package = b""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=str(STATIC), **kwargs)

    def send_head(self):
        if self.path.split("?")[0] == "/basisgen.zip":
            self.send_response(200)
            self.send_header("Content-Type", "application/zip")
            self.send_header("Content-Length", str(len(self.package)))
            self.end_headers()
            return io.BytesIO(self.package)
        try:
            return super().send_head()
        except ValueError:  # a path with a NUL byte, ...
            self.send_error(400, "Bad request path")
            return None

    def end_headers(self):
        self.send_header("Cache-Control", "no-store")  # the page of this code, always
        super().end_headers()

    def log_message(self, format, *args):
        pass


def server(host="127.0.0.1", port=8765) -> http.server.ThreadingHTTPServer:
    """A server of the site (not yet serving); `port` 0 picks a free one.
    `host` may be an IPv6 address (`::1`)."""
    handler = type("Handler", (_Handler,), {"package": package_zip()})
    family = socket.AF_INET6 if ":" in host else socket.AF_INET
    server_class = type("Server", (http.server.ThreadingHTTPServer,), {"address_family": family})
    return server_class((host, port), handler)


def _port(text):
    try:
        port = int(text)
    except ValueError:
        port = -1
    if not 0 <= port <= 65535:
        raise argparse.ArgumentTypeError("{!r} is not a port: an integer from 0 to 65535".format(text))
    return port


def url(host, port):
    """The address of the page served on `host` and `port`, to open in a
    browser on this machine."""
    if host in ("127.0.0.1", "0.0.0.0", ""):
        host = "localhost"
    elif host in ("::1", "::"):
        host = "[::1]"
    elif ":" in host:
        host = "[{}]".format(host)
    return "http://{}:{}/".format(host, port)


def main(argv=None, prog=None):
    parser = argparse.ArgumentParser(
        prog=prog,
        description="The BasisGen web app: serve it here, or write it to a directory to host it. "
                    "The page loads Pyodide, SymPy, NumPy and KaTeX from cdn.jsdelivr.net, and runs "
                    "BasisGen in the browser.",
    )
    parser.add_argument("--build", metavar="DIR", help="write the site to DIR and exit")
    parser.add_argument("--host", default="127.0.0.1",
                        help="the address to listen on (default: 127.0.0.1; ::1 for IPv6, "
                             "0.0.0.0 for every network interface)")
    parser.add_argument("--port", type=_port, default=8765, help="the port (default: 8765; 0: any free one)")
    parser.add_argument("--no-browser", action="store_true", help="do not open the page in a browser")
    arguments = parser.parse_args(argv)

    if arguments.build:
        print("wrote", build(arguments.build))
        return
    try:
        httpd = server(arguments.host, arguments.port)
    except OSError as error:
        reason = error.strerror or str(error)
        hint = ("use another port with --port, or --port 0 for any free one"
                if error.errno == errno.EADDRINUSE else "check the address given with --host")
        print("{}: cannot listen on {} port {}: {}; {}".format(
            parser.prog, arguments.host, arguments.port, reason, hint), file=sys.stderr)
        raise SystemExit(1)
    host, port = httpd.server_address[:2]
    address = url(host, port)
    print("BasisGen web app at {}  (Ctrl-C to stop)".format(address), flush=True)
    if host in ("0.0.0.0", "::"):
        print("(listening on every network interface: other machines use this machine's address)",
              flush=True)
    if not arguments.no_browser:
        threading.Timer(0.5, functools.partial(webbrowser.open, address)).start()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        httpd.server_close()
