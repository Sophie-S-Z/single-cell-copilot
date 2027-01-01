"""A local web server for the review screen. It binds to 127.0.0.1 only."""

from __future__ import annotations

import base64
import json
from contextlib import nullcontext
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import numpy as np

from . import export as exporter
from . import ontology as onto
from .load import tissues
from .session import Session

STATIC = Path(__file__).parent / "static"
_TYPES = {".html": "text/html", ".js": "text/javascript", ".css": "text/css", ".svg": "image/svg+xml"}


def _b64(a: np.ndarray, kind: str) -> str:
    return base64.b64encode(a.astype(kind).tobytes()).decode()


class App:
    """The routes of the review screen over one session."""

    def __init__(self, session: Session, out: Path):
        self.session, self.out = session, out
        self.files: dict[str, str] | None = None

    def state(self) -> dict:
        return self.session.state() | {
            "codes": _b64(self.session.codes, "<u2"),
            "out": str(self.out),
            "exported": self.files,
        }

    def get(self, path: str, q: dict[str, str]) -> dict | None:
        s = self.session
        if path == "/api/state":
            return self.state()
        if path == "/api/map":
            return {"xy": _b64(s.data.xy, "<f4"), "genes": s.data.genes, "tissues": tissues(s.data.species)}
        if path == "/api/markers":
            return {"rows": s.markers(q["cluster"], q["id"]), "name": onto.name(q["id"])}
        if path == "/api/gene":
            return {"values": _b64(s.gene(q["name"]), "<f4")}
        if path == "/api/search":
            return {"hits": onto.search(q.get("q", ""))}
        if path == "/api/summary":
            return s.summary()
        return None

    def post(self, path: str, body: dict) -> dict | None:
        s = self.session
        if path == "/api/label":
            s.label(body["cluster"], body.get("id"), body.get("name", ""), body.get("note", ""), bool(body["reviewed"]))
        elif path == "/api/accept":
            s.accept_supported()
        elif path == "/api/split":
            s.split(body["cluster"])
        elif path == "/api/join":
            s.join(body["cluster"])
        elif path == "/api/tissue":
            s.set_tissue(body["tissue"] or None)
        elif path == "/api/export":
            self.files = exporter.export(s, self.out)
            return self.state()
        else:
            return None
        self.files = None  # the files on disk no longer match the screen
        return self.state()

    def advice(self) -> dict:
        """Ask Claude for a second opinion. The call can take minutes, so the session stays free meanwhile."""
        from . import advisor

        with self.session.lock:
            sent = self.session.summary()
        review = advisor.review(sent)
        with self.session.lock:
            self.session.review = review
            return self.state()


def make_handler(app: App):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):  # keep the terminal quiet
            pass

        def _send(self, status: int, body: bytes, kind: str) -> None:
            self.send_response(status)
            self.send_header("Content-Type", f"{kind}; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def _fail(self, message: str, status: int = HTTPStatus.BAD_REQUEST) -> None:
            self._send(status, json.dumps({"error": message}).encode(), "application/json")

        def _answer(self, call, lock: bool = True) -> None:
            try:
                with app.session.lock if lock else nullcontext():
                    result = call()
            except RuntimeError as e:
                return self._fail(str(e), HTTPStatus.BAD_GATEWAY)
            except (ValueError, KeyError) as e:
                return self._fail(f"Could not do that: {e}")
            except Exception as e:  # keep the screen usable and say what failed
                return self._fail(f"{type(e).__name__}: {e}", HTTPStatus.INTERNAL_SERVER_ERROR)
            if result is None:
                return self._fail("Not found.", HTTPStatus.NOT_FOUND)
            self._send(200, json.dumps(result).encode(), "application/json")

        def _local(self) -> bool:
            """Refuse requests that reach us under another host name (DNS rebinding)."""
            return (self.headers.get("Host") or "").rsplit(":", 1)[0] in ("127.0.0.1", "localhost")

        def do_GET(self):
            if not self._local():
                return self._fail("Forbidden.", HTTPStatus.FORBIDDEN)
            url = urlparse(self.path)
            if url.path.startswith("/api/"):
                return self._answer(lambda: app.get(url.path, {k: v[0] for k, v in parse_qs(url.query).items()}))
            if url.path == "/report" and app.files:
                return self._send(200, Path(app.files["report"]).read_bytes(), "text/html")
            file = (STATIC / ("index.html" if url.path == "/" else url.path.lstrip("/"))).resolve()
            if file.parent != STATIC.resolve() or not file.is_file():
                return self._fail("Not found.", HTTPStatus.NOT_FOUND)
            self._send(200, file.read_bytes(), _TYPES.get(file.suffix, "application/octet-stream"))

        def do_POST(self):
            if not self._local():
                return self._fail("Forbidden.", HTTPStatus.FORBIDDEN)
            # A page on another site cannot send JSON with this header without a preflight we never answer.
            if self.headers.get("Content-Type") != "application/json":
                return self._fail("Expected application/json.", HTTPStatus.UNSUPPORTED_MEDIA_TYPE)
            raw = self.rfile.read(int(self.headers.get("Content-Length") or 0))
            try:
                body = json.loads(raw or b"{}")
            except ValueError:
                return self._fail("The request body is not JSON.")
            text = ("cluster", "id", "name", "note", "tissue")
            if not isinstance(body, dict) or any(not isinstance(body.get(k), (str, type(None))) for k in text):
                return self._fail("The request body has the wrong shape.")
            if self.path == "/api/advice":
                return self._answer(app.advice, lock=False)
            self._answer(lambda: app.post(self.path, body))

    return Handler


def serve(session: Session, out: Path, port: int = 0) -> ThreadingHTTPServer:
    return ThreadingHTTPServer(("127.0.0.1", port), make_handler(App(session, out)))
