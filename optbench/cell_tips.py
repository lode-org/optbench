"""Restore the oversized results files of this OptBench side-branch tip."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

MANIFEST = Path("results") / "cell-tips.json"
_RESOLVE = "https://huggingface.co/datasets"
_USER_AGENT = "optbench-cell-tips"
_CHUNK = 1024 * 1024
_ATTEMPTS = 4


class FetchError(ValueError):
    pass


class _PinnedRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        host = urllib.parse.urlparse(newurl).hostname or ""
        if not (
            host == "huggingface.co"
            or host.endswith(".huggingface.co")
            or host.endswith(".hf.co")
        ):
            raise FetchError(f"refusing redirect to {host}")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def _blob_id(path: Path) -> tuple[str, str, int]:
    size = path.stat().st_size
    sha1 = hashlib.sha1(f"blob {size}\0".encode("ascii"))
    sha256 = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(_CHUNK), b""):
            sha1.update(chunk)
            sha256.update(chunk)
    return sha1.hexdigest(), sha256.hexdigest(), size


def _safe(relative: str, prefix: str) -> Path:
    parts = relative.split("/")
    if parts[0] != prefix or any(part in {"", ".", ".."} for part in parts):
        raise FetchError(f"refusing path {relative}")
    return Path(*parts)


def _download(dataset: str, revision: str, entry: dict, dest: Path) -> None:
    stored = _safe(entry["stored_path"], "cell-tips").as_posix()
    quoted = urllib.parse.quote(stored, safe="/")
    url = f"{_RESOLVE}/{dataset}/resolve/{revision}/{quoted}"
    dest.parent.mkdir(parents=True, exist_ok=True)
    opener = urllib.request.build_opener(_PinnedRedirect)
    delay = 1.0
    for attempt in range(_ATTEMPTS):
        descriptor, name = tempfile.mkstemp(prefix=".cell-tip-", dir=dest.parent)
        temporary = Path(name)
        try:
            request = urllib.request.Request(url, headers={"User-Agent": _USER_AGENT})
            with os.fdopen(descriptor, "wb") as handle, opener.open(request, timeout=120) as response:
                for chunk in iter(lambda: response.read(_CHUNK), b""):
                    handle.write(chunk)
            blob, digest, size = _blob_id(temporary)
            if size != entry["size"] or blob != entry["git_blob"] or digest != entry["sha256"]:
                raise FetchError(f"{entry['path']} does not match the pinned blob")
            os.chmod(temporary, 0o644)
            os.replace(temporary, dest)
            return
        except urllib.error.HTTPError as exc:
            temporary.unlink(missing_ok=True)
            if exc.code not in {429, 500, 502, 503, 504} or attempt == _ATTEMPTS - 1:
                raise FetchError(f"{entry['path']} failed with HTTP {exc.code}") from exc
        except urllib.error.URLError as exc:
            temporary.unlink(missing_ok=True)
            if attempt == _ATTEMPTS - 1:
                raise FetchError(f"{entry['path']} failed: {exc.reason}") from exc
        except Exception:
            temporary.unlink(missing_ok=True)
            raise
        time.sleep(delay)
        delay *= 2


def _keep_out_of_git(root: Path, relative: str) -> None:
    subprocess.run(
        ["git", "-C", str(root), "update-index", "--skip-worktree", "--", relative],
        check=False,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )


def fetch(root: Path) -> tuple[int, int]:
    record = json.loads((root / MANIFEST).read_text(encoding="utf-8"))
    dataset = record["repo_id"]
    revision = record["revision"]
    pending = []
    unchanged = 0
    for entry in record["files"]:
        relative = _safe(entry["path"], "results")
        dest = root / relative
        if dest.is_symlink():
            raise FetchError(f"{entry['path']} is a symlink")
        if dest.exists():
            blob, _digest, _size = _blob_id(dest)
            if blob == entry["git_blob"]:
                unchanged += 1
                _keep_out_of_git(root, entry["path"])
                continue
            if blob != entry.get("replaced_blob"):
                raise FetchError(f"{entry['path']} differs from this tip and was left unchanged")
        pending.append((entry, dest))

    def one(item: tuple[dict, Path]) -> None:
        entry, dest = item
        _download(dataset, revision, entry, dest)

    with ThreadPoolExecutor(max_workers=8) as pool:
        list(pool.map(one, pending))
    for entry in record["files"]:
        _keep_out_of_git(root, entry["path"])
    return len(pending), unchanged


def main() -> None:
    parser = argparse.ArgumentParser(description="Restore this tip's oversized results files from Hugging Face.")
    parser.add_argument("--root", type=Path, default=Path("."))
    args = parser.parse_args()
    downloaded, unchanged = fetch(args.root.resolve())
    print(f"restored {downloaded}, already present {unchanged}")


if __name__ == "__main__":
    main()
