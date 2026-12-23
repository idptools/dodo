"""Transport-level download tests against a real socket and real urllib.

These live apart from ``test_io_fetch.py`` because they cannot be written with a mock. The
defect that motivated them was *introduced by a fix* and was invisible to the existing
test suite for a structural reason: the fakes there model a response as a ``BytesIO`` with
a headers dict, which can express "has a Content-Length" and "has none", but cannot
express ``Transfer-Encoding: chunked``. Chunked framing is a property of ``http.client``'s
parser, not of the object DODO sees, so only a real HTTP exchange exercises it.

The history worth preserving:

1. ``_download_to`` used ``shutil.copyfileobj`` and never compared bytes written against
   the declared length. ``http.client`` deliberately tolerates a short identity-length
   body, so a truncated download completed "successfully" and was committed to the cache
   as permanent silent corruption.
2. The fix added a ``Content-Length`` check -- and read the header unconditionally. But
   RFC 9112 section 6.1 says chunked framing takes precedence and ``Content-Length`` must
   be ignored, which ``http.client`` implements. So a *complete* chunked download was
   rejected as truncated whenever an intermediary added a ``Content-Length``. Every
   endpoint DODO downloads from serves chunked, so a corporate proxy or CDN would have
   broken all structure downloads with a misleading "bytes are missing" error.

Both directions are asserted here, so neither can regress into the other.
"""

from __future__ import annotations

import socket
import threading
import urllib.request
from pathlib import Path
from typing import ClassVar

import pytest

from dodo.exceptions import RetrievalError
from dodo.io import fetch

#: A stand-in body. Contents are irrelevant; only its length is under test.
BODY = b"ATOM  " + b"x" * 5000

#: An allowlisted URL. The probe server is local, but ``_download_to`` checks the URL it
#: is given against DODO's host allowlist before opening anything, and that check should
#: stay exercised rather than be bypassed by passing a localhost URL.
ALLOWED_URL = "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v6.pdb"


def _chunked_frames(body: bytes) -> list[bytes]:
    """Encode ``body`` as a single well-formed HTTP chunk plus the terminator."""
    return [f"{len(body):x}\r\n".encode(), body, b"\r\n", b"0\r\n\r\n"]


def _serve_once(headers: bytes, frames: list[bytes]) -> int:
    """Serve exactly one HTTP response on an ephemeral port, then close. Returns the port."""
    server = socket.socket()
    server.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
    server.bind(("127.0.0.1", 0))
    server.listen(1)
    port = int(server.getsockname()[1])

    def run() -> None:
        try:
            conn, _ = server.accept()
            conn.recv(65535)
            conn.sendall(b"HTTP/1.1 200 OK\r\n" + headers + b"\r\n")
            for frame in frames:
                conn.sendall(frame)
            conn.close()
        except OSError:
            pass
        finally:
            server.close()

    threading.Thread(target=run, daemon=True).start()
    return port


def _download(port: int, destination: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Run ``_download_to`` against the local probe server using real urllib."""
    local = f"http://127.0.0.1:{port}/probe.pdb"
    monkeypatch.setattr(
        fetch,
        "_urlopen",
        lambda url, timeout: urllib.request.urlopen(local, timeout=timeout),
    )
    fetch._download_to(ALLOWED_URL, destination, timeout=10.0)


class TestIdentityLengthVerification:
    """A declared Content-Length must be enforced."""

    def test_truncated_body_is_rejected(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        port = _serve_once(f"Content-Length: {len(BODY)}\r\n".encode(), [BODY[:100]])
        destination = tmp_path / "out.pdb"
        with pytest.raises(RetrievalError, match=r"incomplete|missing"):
            _download(port, destination, monkeypatch)

    def test_truncated_body_is_not_committed_to_the_cache(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The corruption that mattered was permanent, not transient."""
        port = _serve_once(f"Content-Length: {len(BODY)}\r\n".encode(), [BODY[:100]])
        destination = tmp_path / "out.pdb"
        with pytest.raises(RetrievalError):
            _download(port, destination, monkeypatch)
        assert not destination.exists(), "a truncated download must leave nothing behind"
        assert not list(tmp_path.iterdir()), "no partial file may survive either"

    def test_complete_body_is_accepted(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        port = _serve_once(f"Content-Length: {len(BODY)}\r\n".encode(), [BODY])
        destination = tmp_path / "out.pdb"
        _download(port, destination, monkeypatch)
        assert destination.read_bytes() == BODY


class TestChunkedFraming:
    """Chunked framing takes precedence over Content-Length (RFC 9112 section 6.1)."""

    def test_complete_chunked_body_is_accepted(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        port = _serve_once(b"Transfer-Encoding: chunked\r\n", _chunked_frames(BODY))
        destination = tmp_path / "out.pdb"
        _download(port, destination, monkeypatch)
        assert destination.read_bytes() == BODY

    @pytest.mark.parametrize("declared", [99999, 10, 0])
    def test_chunked_body_ignores_a_contradictory_content_length(
        self, declared: int, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """A complete chunked download must not be rejected over a stale Content-Length.

        This is the regression. An intermediary that adds a Content-Length to a chunked
        response would otherwise break every structure download -- and all of AFDB's and
        RCSB's endpoints serve chunked, so it would break all of them at once. Both a
        too-large and a too-small declared value are tested, since the naive check had a
        separate failure branch for each.
        """
        port = _serve_once(
            b"Transfer-Encoding: chunked\r\nContent-Length: %d\r\n" % declared,
            _chunked_frames(BODY),
        )
        destination = tmp_path / "out.pdb"
        _download(port, destination, monkeypatch)
        assert destination.read_bytes() == BODY

    def test_truncated_chunked_body_is_still_caught(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Ignoring Content-Length must not mean giving up on chunked truncation.

        A chunk header promising more than arrives is a framing violation, so
        ``http.client`` raises ``IncompleteRead`` -- which is an ``HTTPException``, not an
        ``OSError``, and so needs its own handler to become a ``RetrievalError``.
        """
        frames = [f"{len(BODY):x}\r\n".encode(), BODY[:100]]  # promises more, then hangs up
        port = _serve_once(b"Transfer-Encoding: chunked\r\n", frames)
        destination = tmp_path / "out.pdb"
        with pytest.raises(RetrievalError):
            _download(port, destination, monkeypatch)
        assert not destination.exists()


class TestContentLengthHelper:
    """Unit-level checks on the framing decision itself."""

    def test_chunked_response_declares_nothing_to_verify(self) -> None:
        class Chunked:
            chunked = True
            headers: ClassVar[dict[str, str]] = {"Content-Length": "99999"}

        assert fetch._content_length(Chunked()) is None

    def test_identity_response_declares_its_length(self) -> None:
        class Identity:
            chunked = False
            headers: ClassVar[dict[str, str]] = {"Content-Length": "5006"}

        assert fetch._content_length(Identity()) == 5006

    @pytest.mark.parametrize("raw", ["", "abc", "12.5", "-1", None])
    def test_unusable_header_declares_nothing(self, raw: str | None) -> None:
        class Mangled:
            chunked = False
            headers = {"Content-Length": raw} if raw is not None else {}

        assert fetch._content_length(Mangled()) is None


class TestCacheGeneration:
    """The cache directory carries a generation so untrustworthy entries are abandoned."""

    def test_cache_dir_includes_the_generation(self, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setenv("DODO_CACHE_DIR", "/tmp/dodo-test-cache")
        assert fetch.default_cache_dir().name == fetch.CACHE_GENERATION

    def test_generation_applies_to_the_override_too(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """An override must not be able to resurrect a pre-verification cache layout."""
        monkeypatch.setenv("DODO_CACHE_DIR", "/tmp/dodo-test-cache")
        resolved = fetch.default_cache_dir()
        assert resolved == Path("/tmp/dodo-test-cache") / fetch.CACHE_GENERATION


def _serve_in_turn(responses: list[bytes]) -> tuple[int, list[str]]:
    """Serve one canned response per connection, in order, on an ephemeral port.

    ``{port}`` in a response is replaced by the port. Returns the port and a list that fills
    with the request line and ``Host`` header of each request as it arrives.
    """
    server = socket.socket()
    server.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
    server.bind(("127.0.0.1", 0))
    server.listen(len(responses))
    port = int(server.getsockname()[1])
    seen: list[str] = []

    def run() -> None:
        try:
            for response in responses:
                conn, _ = server.accept()
                request = conn.recv(65535).decode("latin-1").splitlines()
                host = next(line for line in request if line.lower().startswith("host:"))
                seen.append(f"{request[0]} | {host}")
                conn.sendall(response.replace(b"{port}", str(port).encode()))
                conn.close()
        except OSError:
            pass
        finally:
            server.close()

    threading.Thread(target=run, daemon=True).start()
    return port, seen


def _through_dodos_opener(port: int, monkeypatch: pytest.MonkeyPatch) -> None:
    """Send DODO's next request to the local server, through DODO's own ``_urlopen``.

    Only the first hop is swapped for the loopback address; what happens when that hop answers
    with a redirect is left entirely to the code under test.
    """
    real = fetch._urlopen
    local = urllib.request.Request(f"http://127.0.0.1:{port}/download/1ABC.pdb")
    monkeypatch.setattr(fetch, "_urlopen", lambda _request, timeout: real(local, timeout))


class TestRedirects:
    """A redirect target is a URL out of a remote response, and gets the allowlist check too.

    The check was applied to the URL DODO asked for and to nothing after it. ``urllib`` follows
    redirects by itself, so an allowed host that answered 302 sent the request -- and the file
    that landed in the cache -- to any host, over plain http.
    """

    REDIRECT = (
        b"HTTP/1.1 302 Found\r\n"
        b"Location: http://localhost:{port}/elsewhere/other.pdb\r\n"
        b"Content-Length: 0\r\n\r\n"
    )
    FILE = b"HTTP/1.1 200 OK\r\nContent-Length: %d\r\n\r\n" % len(BODY) + BODY

    def test_a_redirect_off_the_allowlist_is_refused_and_nothing_is_cached(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        port, seen = _serve_in_turn([self.REDIRECT, self.FILE])
        _through_dodos_opener(port, monkeypatch)
        destination = tmp_path / "out.pdb"
        with pytest.raises(RetrievalError, match="Refusing to fetch 'http://localhost"):
            fetch._download_to(ALLOWED_URL, destination, timeout=10.0)
        assert not destination.exists()
        assert not list(tmp_path.iterdir()), "no partial file may survive either"
        assert len(seen) == 1, "the redirect target must never have been requested"

    def test_fetch_pdb_reports_it_as_a_retrieval_error(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        port, _ = _serve_in_turn([self.REDIRECT, self.FILE])
        _through_dodos_opener(port, monkeypatch)
        with pytest.raises(RetrievalError, match="Refusing to fetch"):
            fetch.fetch_pdb("1ABC", format="pdb", cache_dir=tmp_path)
        assert not list((tmp_path / "pdb").glob("*"))

    def test_a_redirect_that_stays_on_the_allowlist_is_followed(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """With the loopback names on the allowlist, the same redirect is an ordinary one."""
        monkeypatch.setattr(fetch, "_ALLOWED_HOSTS", frozenset({"localhost", "127.0.0.1"}))
        monkeypatch.setattr(fetch, "_ALLOWED_SCHEMES", frozenset({"http"}))
        port, seen = _serve_in_turn([self.REDIRECT, self.FILE])
        destination = tmp_path / "out.pdb"
        fetch._download_to(f"http://127.0.0.1:{port}/download/1ABC.pdb", destination, timeout=10.0)
        assert destination.read_bytes() == BODY
        assert [line.split(" | ")[1] for line in seen] == [
            f"Host: 127.0.0.1:{port}",
            f"Host: localhost:{port}",
        ]

    def test_every_hop_is_checked_not_only_the_first_redirect(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Allowed, allowed, then not: the chain is cut at the hop that leaves the allowlist."""
        monkeypatch.setattr(fetch, "_ALLOWED_HOSTS", frozenset({"127.0.0.1"}))
        monkeypatch.setattr(fetch, "_ALLOWED_SCHEMES", frozenset({"http"}))
        stay = (
            b"HTTP/1.1 302 Found\r\nLocation: http://127.0.0.1:{port}/second\r\n"
            b"Content-Length: 0\r\n\r\n"
        )
        port, seen = _serve_in_turn([stay, self.REDIRECT, self.FILE])
        with pytest.raises(RetrievalError, match="Refusing to fetch 'http://localhost"):
            fetch._download_to(f"http://127.0.0.1:{port}/first", tmp_path / "out.pdb", timeout=10.0)
        assert len(seen) == 2
