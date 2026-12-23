from __future__ import annotations

import hashlib
import http.server
import json
import socket
import threading
from pathlib import Path

import pytest

from optbench import results_store

REVISION = "0" * 40
ROW = b"force_calls 12\n"


def _oid(data: bytes) -> str:
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


class _Dataset(http.server.BaseHTTPRequestHandler):
    tree: dict[str, list[dict]] = {}
    blobs: dict[str, bytes] = {}
    drops: dict[str, int] = {}
    truncations: dict[str, int] = {}

    def do_GET(self):
        if self.drops.get(self.path, 0):
            self.drops[self.path] -= 1
            self.connection.shutdown(socket.SHUT_RDWR)
            return
        if self.path in self.tree:
            body = json.dumps(self.tree[self.path]).encode()
        elif self.path in self.blobs:
            body = self.blobs[self.path]
        else:
            self.send_error(404)
            return
        self.send_response(200)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        if self.truncations.get(self.path, 0):
            self.truncations[self.path] -= 1
            self.wfile.write(body[: len(body) // 2])
            self.wfile.flush()
            self.connection.shutdown(socket.SHUT_RDWR)
            return
        self.wfile.write(body)

    def log_message(self, *args):
        pass


@pytest.fixture
def dataset(monkeypatch, tmp_path: Path):
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _Dataset)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    base = f"http://127.0.0.1:{server.server_port}"
    monkeypatch.setattr(results_store, "_API", f"{base}/api")
    monkeypatch.setattr(results_store, "_RESOLVE", base)
    monkeypatch.setattr(results_store.time, "sleep", lambda _seconds: None)
    _Dataset.tree = {
        f"/api/o/n/tree/{REVISION}/results": [
            {"type": "directory", "path": "results/campaign"},
            {"type": "file", "path": "results/README.md", "size": 1, "oid": _oid(b"x")},
        ],
        f"/api/o/n/tree/{REVISION}/results/campaign": [
            {"type": "file", "path": "results/campaign/row.dat", "size": len(ROW), "oid": _oid(ROW)},
        ],
    }
    _Dataset.blobs = {f"/o/n/resolve/{REVISION}/results/campaign/row.dat": ROW}
    _Dataset.drops = {}
    _Dataset.truncations = {}
    (tmp_path / "results").mkdir()
    (tmp_path / "results" / "store.toml").write_text(
        f'repo_id = "o/n"\nrevision = "{REVISION}"\n', encoding="utf-8"
    )
    yield tmp_path
    server.shutdown()


def test_fetch_restores_the_pinned_file_after_dropped_connections(dataset: Path):
    _Dataset.drops = {
        f"/api/o/n/tree/{REVISION}/results": 1,
        f"/o/n/resolve/{REVISION}/results/campaign/row.dat": 2,
    }
    _Dataset.truncations = {f"/o/n/resolve/{REVISION}/results/campaign/row.dat": 1}
    report = results_store.fetch(dataset)
    assert (dataset / "results" / "campaign" / "row.dat").read_bytes() == ROW
    assert (report.files, report.downloaded, report.unchanged) == (1, 1, 0)
    assert not (dataset / "results" / "README.md").exists()
    assert results_store.fetch(dataset).unchanged == 1


def test_fetch_fails_cleanly_when_the_connection_keeps_dropping(dataset: Path):
    _Dataset.drops = {f"/o/n/resolve/{REVISION}/results/campaign/row.dat": 100}
    with pytest.raises(results_store.FetchError, match="row.dat"):
        results_store.fetch(dataset)
    assert list((dataset / "results" / "campaign").iterdir()) == []


def test_fetch_rejects_a_blob_that_does_not_match_its_pin(dataset: Path):
    _Dataset.blobs[f"/o/n/resolve/{REVISION}/results/campaign/row.dat"] = b"force_calls 13\n"
    with pytest.raises(results_store.FetchError, match="pinned blob"):
        results_store.fetch(dataset)
    assert list((dataset / "results" / "campaign").iterdir()) == []


def test_fetch_leaves_a_differing_local_file_unchanged(dataset: Path):
    local = dataset / "results" / "campaign" / "row.dat"
    local.parent.mkdir()
    local.write_bytes(b"edited\n")
    with pytest.raises(results_store.FetchError, match="left unchanged"):
        results_store.fetch(dataset)
    assert local.read_bytes() == b"edited\n"


def test_fetch_refuses_a_listed_path_outside_results(dataset: Path):
    _Dataset.tree[f"/api/o/n/tree/{REVISION}/results/campaign"] = [
        {"type": "file", "path": "results/../escape.dat", "size": 1, "oid": _oid(b"x")},
    ]
    with pytest.raises(results_store.FetchError, match="refusing"):
        results_store.fetch(dataset)
    assert not (dataset / "escape.dat").exists()


@pytest.mark.parametrize(
    "text",
    [
        'repo_id = "o/n"\nrevision = "main"\n',
        f'repo_id = "o"\nrevision = "{REVISION}"\n',
        "repo_id = ",
    ],
)
def test_a_pin_must_name_a_dataset_and_a_full_commit(tmp_path: Path, text: str):
    (tmp_path / "results").mkdir()
    (tmp_path / "results" / "store.toml").write_text(text, encoding="utf-8")
    with pytest.raises(results_store.FetchError):
        results_store.load_pin(tmp_path)
