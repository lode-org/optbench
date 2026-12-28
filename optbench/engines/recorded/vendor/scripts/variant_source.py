#!/usr/bin/env python3
"""Make a verified, detached worktree of gpr_optim at an exact revision.

usage: variant_source.py --name N --revision SHA --repo DIR --worktree-root DIR
           [--bundle FILE | --remote URL] [--wrap NAME ...] --out JSON

The revision comes from the repository's own objects, a git bundle (unpushed
commits) or a fetch of the SHA from a remote. The worktree is named after the
commit (<root>/src-<sha9>), so every variant at one commit shares one tree.
After creation or reuse it must satisfy: HEAD equals the revision, the tracked
files are clean, and each named subproject wrap is a checkout at the revision
its .wrap file names (fetched when absent). The record lists the tree hash,
the wrap heads and the bundle hash.
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
import fcntl
import hashlib
import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from source_wraps import DEFAULT_WRAPS, WrapError, ensure, runtime_wrap_names  # noqa: E402

FULL = 40


class SourceError(RuntimeError):
    pass


def git(directory: Path, *argv: str, check: bool = True) -> str:
    done = subprocess.run(["git", "-C", str(directory), *argv], capture_output=True, text=True)
    if check and done.returncode != 0:
        raise SourceError(f"git {' '.join(argv)} in {directory}: {done.stderr.strip()}")
    return done.stdout.strip() if done.returncode == 0 else ""


def has_commit(repo: Path, revision: str) -> bool:
    return subprocess.run(["git", "-C", str(repo), "cat-file", "-e", f"{revision}^{{commit}}"],
                          capture_output=True).returncode == 0


def obtain(repo: Path, revision: str, name: str, bundle: Path | None, remote: str | None) -> str | None:
    """Make the commit available in repo; return the bundle sha256 when one was used."""
    if has_commit(repo, revision):
        return None
    digest = None
    if bundle is not None:
        digest = hashlib.sha256(bundle.read_bytes()).hexdigest()
        git(repo, "fetch", "-q", str(bundle), f"+refs/heads/*:refs/bundles/{name}/*")
    elif remote is not None:
        git(repo, "fetch", "-q", remote, revision)
    if not has_commit(repo, revision):
        raise SourceError(f"revision {revision} is not available from the repository, bundle or remote")
    return digest


@contextmanager
def source_preparation_lock(root):
    """Serialize checkout population and configuration of shared dependencies."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    with (root / ".variant-source.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        yield


def prepare(name, revision, repo, root, bundle=None, remote=None, wraps=DEFAULT_WRAPS) -> dict:
    if len(revision) != FULL or any(c not in "0123456789abcdef" for c in revision):
        raise SourceError("the revision must be a full 40-hex commit id")
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    # Variants at one revision share a source tree and dependency checkouts.
    # A peer must not inspect the tree while git is still populating it.
    with source_preparation_lock(root):
        return prepare_locked(name, revision, repo, root, bundle, remote, wraps)


def prepare_locked(name, revision, repo, root, bundle, remote, wraps) -> dict:
    repo = Path(repo)
    bundle_sha = obtain(repo, revision, name, Path(bundle) if bundle else None, remote)
    worktree = Path(root) / f"src-{revision[:9]}"
    if not worktree.exists():
        git(repo, "worktree", "add", "-q", "--detach", str(worktree), revision)
    head = git(worktree, "rev-parse", "HEAD")
    if head != revision:
        raise SourceError(f"{worktree} is at {head}, not {revision}")
    changed = git(worktree, "status", "--porcelain", "--untracked-files=no")
    if changed:
        raise SourceError(f"{worktree} has uncommitted tracked changes:\n{changed}")
    try:
        records = ensure(worktree, runtime_wrap_names(worktree, wraps))
    except WrapError as error:
        raise SourceError(str(error)) from error
    return {"name": name, "revision": revision, "tree": git(worktree, "rev-parse", "HEAD^{tree}"),
            "worktree": str(worktree), "bundle_sha256": bundle_sha, "wraps": records}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--name", required=True)
    parser.add_argument("--revision", required=True)
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--worktree-root", type=Path, required=True)
    parser.add_argument("--bundle", type=Path)
    parser.add_argument("--remote")
    parser.add_argument("--wrap", action="append", dest="wraps")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        record = prepare(args.name, args.revision, args.repo, args.worktree_root, args.bundle,
                         args.remote, args.wraps or DEFAULT_WRAPS)
    except SourceError as error:
        print(f"variant_source: {error}", file=sys.stderr)
        return 1
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record))
    return 0


if __name__ == "__main__":
    sys.exit(main())
