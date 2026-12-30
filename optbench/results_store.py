from __future__ import annotations

import hashlib
import http.client
import json
import os
import tempfile
import time
import tomllib
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from email.utils import parsedate_to_datetime
from pathlib import Path

STORE = Path("results") / "store.toml"
PIN = STORE
_API = "https://huggingface.co/api/datasets"
_RESOLVE = "https://huggingface.co/datasets"
_USER_AGENT = "optbench-fetch"
_WORKERS = 8
_ATTEMPTS = 4
_CHUNK = 1024 * 1024
_TRANSIENT = (OSError, http.client.HTTPException)


class FetchError(ValueError):
    pass


@dataclass(frozen=True)
class RemoteFile:
    path: str
    size: int
    oid: str
    sha256: str | None


@dataclass(frozen=True)
class FetchReport:
    dataset: str
    revision: str
    files: int
    downloaded: int
    unchanged: int


class _PinnedRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        host = urllib.parse.urlparse(newurl).hostname or ""
        allowed = (
            host == "huggingface.co"
            or host.endswith(".huggingface.co")
            or host.endswith(".hf.co")
        )
        if not allowed:
            raise FetchError(f"refusing redirect to {host}")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def _opener() -> urllib.request.OpenerDirector:
    return urllib.request.build_opener(_PinnedRedirect)


def load_pin(root: Path) -> tuple[str, str]:
    path = root / PIN
    label = PIN.as_posix()
    if not path.is_file():
        raise FetchError(f"missing {label}")
    try:
        record = tomllib.loads(path.read_text(encoding="utf-8"))
    except tomllib.TOMLDecodeError as exc:
        raise FetchError(f"{label} is not valid TOML") from exc
    dataset = record.get("repo_id")
    revision = record.get("revision")
    if not isinstance(dataset, str) or dataset.count("/") != 1:
        raise FetchError(f"{label} repo_id must be a dataset id")
    owner, name = dataset.split("/")
    if not owner or not name:
        raise FetchError(f"{label} repo_id must be a dataset id")
    if not isinstance(revision, str) or _not_commit(revision):
        raise FetchError(f"{label} revision must be a 40-character commit")
    return dataset, revision


def _not_commit(revision: str) -> bool:
    return len(revision) != 40 or any(character not in "0123456789abcdef" for character in revision)


def _retry_delay(error: urllib.error.HTTPError, backoff: float) -> float:
    """Respect the server's wait time without shortening the local backoff."""
    headers = error.headers
    if not headers:
        return backoff
    retry = headers.get("Retry-After", "").strip()
    if retry.isascii() and retry.isdecimal():
        return max(backoff, float(retry))
    if retry:
        try:
            when = parsedate_to_datetime(retry)
            if when.tzinfo is not None:
                return max(backoff, when.timestamp() - time.time())
        except (ValueError, OverflowError, OSError):
            pass
    if error.code == 429:
        # A Hub resolver reports seconds to the end of the current window.
        for field in headers.get("RateLimit", "").split(";"):
            key, _, value = field.strip().partition("=")
            if key == "t" and value.isascii() and value.isdecimal():
                return max(backoff, float(value) + 1.0)
    return backoff


def _open(opener: urllib.request.OpenerDirector, url: str, label: str):
    request = urllib.request.Request(url, headers={"User-Agent": _USER_AGENT})
    delay = 1.0
    for attempt in range(_ATTEMPTS):
        wait = delay
        try:
            return opener.open(request, timeout=120)
        except FetchError:
            raise
        except urllib.error.HTTPError as exc:
            with exc:
                if exc.code not in {429, 500, 502, 503, 504} or attempt == _ATTEMPTS - 1:
                    raise FetchError(f"{label} failed with HTTP {exc.code}") from exc
                wait = _retry_delay(exc, delay)
        except _TRANSIENT as exc:
            if attempt == _ATTEMPTS - 1:
                raise FetchError(f"{label} failed: {getattr(exc, 'reason', exc)}") from exc
        time.sleep(wait)
        delay *= 2
    raise FetchError(f"{label} failed")


def _next_url(header: str | None) -> str | None:
    if not header:
        return None
    for part in header.split(","):
        url, _, rel = part.partition(";")
        if 'rel="next"' not in rel:
            continue
        link = url.strip()
        if link.startswith("<") and link.endswith(">"):
            link = link[1:-1]
        host = urllib.parse.urlparse(link).hostname
        if host != "huggingface.co":
            raise FetchError("refusing a dataset listing outside huggingface.co")
        return link
    return None


def _remote(item: dict) -> RemoteFile:
    path = str(item.get("path") or "")
    parts = path.split("/")
    if parts[0] != "results" or any(part in {"", ".", ".."} for part in parts):
        raise FetchError(f"refusing dataset path {path}")
    lfs = item.get("lfs") if isinstance(item.get("lfs"), dict) else {}
    digest = lfs.get("oid") if isinstance(lfs, dict) else None
    try:
        size = int(item["size"])
        oid = str(item["oid"])
    except (KeyError, TypeError, ValueError) as exc:
        raise FetchError(f"{path} has no pinned size") from exc
    return RemoteFile(path=path, size=size, oid=oid, sha256=str(digest) if digest else None)


def _stored(name: str) -> bool:
    path = Path(name)
    if path.parts[:2] == ("results", "board"):
        return False
    if path.suffix in {".py", ".md"}:
        return False
    if name == STORE.as_posix():
        return False
    return name.startswith("results/")


def list_results(dataset: str, revision: str) -> list[RemoteFile]:
    opener = _opener()
    found: dict[str, RemoteFile] = {}

    def walk(prefix: str) -> None:
        quoted = urllib.parse.quote(prefix, safe="/")
        url: str | None = f"{_API}/{dataset}/tree/{revision}/{quoted}"
        while url:
            with _open(opener, url, "dataset listing") as response:
                link = response.headers.get("Link")
                try:
                    page = json.loads(response.read().decode("utf-8"))
                except json.JSONDecodeError as exc:
                    raise FetchError("dataset listing was not JSON") from exc
            if not isinstance(page, list):
                raise FetchError("dataset listing was not a file list")
            for item in page:
                if not isinstance(item, dict):
                    raise FetchError("dataset listing had an unexpected entry")
                kind = item.get("type")
                if kind == "directory":
                    walk(str(item.get("path") or ""))
                elif kind == "file":
                    remote = _remote(item)
                    found[remote.path] = remote
            url = _next_url(link)

    walk("results")
    selected = [found[path] for path in sorted(found) if _stored(path)]
    if not selected:
        raise FetchError(f"{dataset} at {revision} has no results files")
    return selected


def _destination(root: Path, relative: str) -> Path:
    parts = relative.split("/")
    if parts[0] != "results" or any(part in {"", ".", ".."} for part in parts):
        raise FetchError(f"refusing to write {relative}")
    path = root.joinpath(*parts)
    resolved_root = root.resolve()
    resolved = path.resolve()
    if resolved_root != resolved and resolved_root not in resolved.parents:
        raise FetchError(f"refusing to write {relative}")
    return path


def _digests(path: Path, size: int) -> tuple[str, str]:
    sha1 = hashlib.sha1()
    sha256 = hashlib.sha256()
    sha1.update(f"blob {size}\0".encode("ascii"))
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(_CHUNK), b""):
            sha1.update(chunk)
            sha256.update(chunk)
    return sha1.hexdigest(), sha256.hexdigest()


def _matches(path: Path, remote: RemoteFile) -> bool:
    if path.is_symlink() or not path.is_file():
        return False
    if path.stat().st_size != remote.size:
        return False
    sha1, sha256 = _digests(path, remote.size)
    if remote.sha256:
        return sha256 == remote.sha256
    return sha1 == remote.oid


def _download(dataset: str, revision: str, remote: RemoteFile, root: Path) -> None:
    dest = _destination(root, remote.path)
    if dest.exists():
        if _matches(dest, remote):
            return
        raise FetchError(f"{remote.path} differs from the pinned dataset and was left unchanged")
    dest.parent.mkdir(parents=True, exist_ok=True)
    delay = 1.0
    for attempt in range(_ATTEMPTS):
        try:
            _stream(dataset, revision, remote, dest)
            return
        except _TRANSIENT as exc:
            if attempt == _ATTEMPTS - 1:
                raise FetchError(f"{remote.path} download failed: {exc}") from exc
        time.sleep(delay)
        delay *= 2


def _stream(dataset: str, revision: str, remote: RemoteFile, dest: Path) -> None:
    quoted = urllib.parse.quote(remote.path, safe="/")
    url = f"{_RESOLVE}/{dataset}/resolve/{revision}/{quoted}"
    sha1 = hashlib.sha1()
    sha256 = hashlib.sha256()
    sha1.update(f"blob {remote.size}\0".encode("ascii"))
    written = 0
    descriptor, temporary_name = tempfile.mkstemp(prefix=".fetch-", dir=dest.parent)
    temporary = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "wb") as handle:
            with _open(_opener(), url, remote.path) as response:
                while True:
                    chunk = response.read(_CHUNK)
                    if not chunk:
                        break
                    handle.write(chunk)
                    sha1.update(chunk)
                    sha256.update(chunk)
                    written += len(chunk)
        if written < remote.size:
            raise http.client.IncompleteRead(b"", remote.size - written)
        if written != remote.size:
            raise FetchError(f"{remote.path} is {written} bytes, pinned size is {remote.size}")
        if remote.sha256 and sha256.hexdigest() != remote.sha256:
            raise FetchError(f"{remote.path} does not match the pinned digest")
        if not remote.sha256 and sha1.hexdigest() != remote.oid:
            raise FetchError(f"{remote.path} does not match the pinned blob")
        os.chmod(temporary, 0o644)
        os.replace(temporary, dest)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise


def fetch(root: Path = Path(".")) -> FetchReport:
    root = Path(root)
    dataset, revision = load_pin(root)
    remote_files = list_results(dataset, revision)
    missing: list[RemoteFile] = []
    differed: list[str] = []
    unchanged = 0
    for remote in remote_files:
        dest = _destination(root, remote.path)
        if not dest.exists():
            missing.append(remote)
            continue
        if _matches(dest, remote):
            unchanged += 1
            continue
        differed.append(remote.path)
    if differed:
        preview = ", ".join(differed[:5])
        if len(differed) == 1:
            raise FetchError(f"1 file differs from {revision} and was left unchanged: {preview}")
        raise FetchError(
            f"{len(differed)} files differ from {revision} and were left unchanged: {preview}"
        )
    if missing:
        workers = min(_WORKERS, len(missing))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = [
                pool.submit(_download, dataset, revision, remote, root) for remote in missing
            ]
            for future in as_completed(futures):
                future.result()
    return FetchReport(
        dataset=dataset,
        revision=revision,
        files=len(remote_files),
        downloaded=len(missing),
        unchanged=unchanged,
    )


def push(root: Path = Path(".")) -> str:
    from huggingface_hub import CommitOperationAdd, HfApi

    root = Path(root)
    dataset, _revision = load_pin(root)
    operations = []
    for path in sorted((root / "results").rglob("*")):
        if not path.is_file() or path.name.startswith(".fetch-"):
            continue
        name = path.relative_to(root).as_posix()
        if _stored(name):
            operations.append(CommitOperationAdd(path_in_repo=name, path_or_fileobj=str(path)))
    info = HfApi().create_commit(
        repo_id=dataset,
        repo_type="dataset",
        operations=operations,
        commit_message="Store the OptBench results",
    )
    revision = info.oid
    (root / STORE).write_text(
        f'repo_id = "{dataset}"\nrevision = "{revision}"\n',
        encoding="utf-8",
    )
    return revision
