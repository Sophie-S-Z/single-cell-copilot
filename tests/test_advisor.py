"""The second opinion against a local stand-in for the Claude API. Nothing leaves the machine."""

from __future__ import annotations

import json
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.error import HTTPError
from urllib.request import Request, urlopen

import pytest

pytest.importorskip("anthropic")

from sccopilot import advisor  # noqa: E402

REVIEW = {"summary": "Looks fine.", "notes": [{"cluster": "0", "advice": "Check CD3D."}]}


@pytest.fixture
def fake(monkeypatch, tmp_path):
    """A Messages endpoint. Set `answer` to (status, stop reason, text) before the call."""
    state = {"answer": (200, "end_turn", json.dumps(REVIEW)), "seen": [], "gate": None}

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def do_POST(self):
            body = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
            state["seen"].append({"path": self.path, "beta": self.headers.get("anthropic-beta"), "body": body})
            if state["gate"]:
                state["gate"].wait(10)
            status, stop, text = state["answer"]
            message = {
                "id": "msg_1",
                "type": "message",
                "role": "assistant",
                "model": body["model"],
                "content": [{"type": "text", "text": text}],
                "stop_reason": stop,
                "stop_sequence": None,
                "usage": {"input_tokens": 10, "output_tokens": 10},
            }
            if status != 200:
                message = {"type": "error", "error": {"type": "invalid_request_error", "message": "bad"}}
            out = json.dumps(message).encode()
            self.send_response(status)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(out)))
            self.end_headers()
            self.wfile.write(out)

    httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    for name in ("ANTHROPIC_AUTH_TOKEN", "ANTHROPIC_PROFILE"):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    monkeypatch.setenv("ANTHROPIC_API_KEY", "test")
    monkeypatch.setenv("ANTHROPIC_BASE_URL", f"http://127.0.0.1:{httpd.server_address[1]}")
    yield state
    httpd.shutdown()
    httpd.server_close()


def test_review_returns_the_notes_and_keeps_the_request_shape(fake):
    assert advisor.review({"species": "human", "clusters": []}) == REVIEW
    (sent,) = fake["seen"]
    assert sent["path"].startswith("/v1/messages") and "server-side-fallback-2026-07-01" in sent["beta"]
    body = sent["body"]
    assert body["model"] == "claude-opus-5-6" and body["fallbacks"] == "default" and body["max_tokens"] == 16000
    assert json.loads(body["messages"][0]["content"]) == {"species": "human", "clusters": []}


@pytest.mark.parametrize(
    "answer, message",
    [
        ((200, "schema_enforcement_failed", '{"summary": "x"'), "no usable review. Try again"),
        ((200, "refusal", json.dumps(REVIEW)), "stop reason: refusal"),
        ((400, None, ""), "returned an error \\(400\\)"),
    ],
)
def test_failed_answers_give_a_plain_message(fake, answer, message):
    fake["answer"] = answer
    with pytest.raises(RuntimeError, match=message):
        advisor.review({})


def test_missing_credentials(fake, monkeypatch):
    monkeypatch.delenv("ANTHROPIC_API_KEY")
    with pytest.raises(RuntimeError, match="No Claude credentials found"):
        advisor.review({})
    assert not fake["seen"]


def test_an_old_sdk_is_named_as_such(fake, monkeypatch):
    monkeypatch.setattr(advisor, "version", lambda name: "0.75.0")
    with pytest.raises(RuntimeError, match="too old"):
        advisor.review({})


def test_other_type_errors_are_not_called_missing_credentials(fake, monkeypatch):
    import anthropic

    def broken(*args, **kwargs):
        raise TypeError("parse() got an unexpected keyword argument 'fallbacks'")

    monkeypatch.setattr(anthropic.resources.beta.messages.Messages, "parse", broken)
    with pytest.raises(TypeError, match="fallbacks"):
        advisor.review({})


def test_the_screen_stays_usable_while_claude_answers(fake, tmp_path):
    from test_copilot import make

    from sccopilot.load import load
    from sccopilot.server import serve
    from sccopilot.session import Session

    httpd = serve(Session(load(make(tmp_path))), tmp_path / "out")
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{httpd.server_address[1]}"
    post = Request(base + "/api/advice", b"{}", {"Content-Type": "application/json"})
    fake["gate"] = threading.Event()
    result = {}
    asking = threading.Thread(target=lambda: result.update(json.loads(urlopen(post).read())))
    try:
        asking.start()
        while not fake["seen"]:
            threading.Event().wait(0.02)
        with urlopen(base + "/api/state", timeout=5) as r:  # answers while the call to Claude waits
            assert len(json.loads(r.read())["clusters"]) == 4
        fake["gate"].set()
        asking.join(10)
        assert result["review"] == REVIEW

        fake["gate"], fake["answer"] = None, (200, "schema_enforcement_failed", "{")
        with pytest.raises(HTTPError) as e:
            urlopen(post)
        assert e.value.code == 502 and "no usable review" in json.loads(e.value.read())["error"]
    finally:
        fake["gate"] and fake["gate"].set()
        httpd.shutdown()
        httpd.server_close()
