#!/usr/bin/env python3
"""Check, and where missing populate, the meson wrap checkouts of a source tree.

usage: source_wraps.py SOURCE [--wrap NAME ...] [--no-populate] [--json OUT]

A source worktree carries subprojects/<name>.wrap files but not the
subprojects themselves. The campaign reads files from some of them (rgpot
for the schema and the oracle engine), so each named wrap must be a git
checkout at the revision its .wrap file names:
  - missing, empty, or a symbolic link  -> a real checkout is made
    (git init, fetch of the pinned revision, detached checkout);
  - a checkout at another revision       -> an error naming both revisions;
    the checkout is never moved, because it may carry work.
A wrap-file wrap names an archive by URL and SHA-256 instead of a revision:
  - the archive is fetched into subprojects/packagecache when absent, and a
    file whose hash differs from the wrap's source_hash is an error;
  - a missing directory is extracted from it; an existing one must hold every
    archive member unchanged, and is never replaced.
An explicit archive can verify a standalone dependency or its declared subtree
in a compound source archive. Compound archives retain the source revision and
subdirectory together with the dependency revision; all staged source files
must match the archive.
The result is a record per wrap (name, url, revision, head) for plan.json.
"""

from __future__ import annotations

import argparse
import configparser
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.error
import urllib.request
from pathlib import Path

DEFAULT_WRAPS = ("rgpot",)
RUNTIME_WRAPS = ("rgmin", "rgsaddle-headers", "rgpot", "minimage", "linkcell",
                 "readcon-core", "readcon-db", "anneal", "gpulite", "fortcuh2", "ira")
FULL_SHA = re.compile(r"^[0-9a-f]{40}$")
SHA256 = re.compile(r"^[0-9a-f]{64}$")
ARCHIVE_KEYS = ("directory", "source_url", "source_filename", "source_hash")


class WrapError(RuntimeError):
    pass


def runtime_wrap_names(source: Path, names=DEFAULT_WRAPS) -> list[str]:
    """Include each runtime dependency declared by this source revision."""
    present = (name for name in RUNTIME_WRAPS
               if (Path(source) / "subprojects" / f"{name}.wrap").is_file())
    return list(dict.fromkeys([*names, *present]))


def git(directory: Path, *argv: str, env=None) -> str:
    done = subprocess.run(["git", "-C", str(directory), *argv],
                          capture_output=True, text=True, env=env)
    if done.returncode != 0:
        raise WrapError(f"git {' '.join(argv)} in {directory}: {done.stderr.strip()}")
    return done.stdout.strip()


def read_wrap(source: Path, name: str) -> dict[str, str]:
    path = source / "subprojects" / f"{name}.wrap"
    if not path.is_file():
        raise WrapError(f"{path} does not exist")
    parser = configparser.ConfigParser()
    parser.read(path)
    if "wrap-file" in parser:
        section = parser["wrap-file"]
        absent = [key for key in ARCHIVE_KEYS if not section.get(key, "").strip()]
        if absent:
            raise WrapError(f"{path} lacks {', '.join(absent)}")
        # diff_files is the patch list meson applies after extracting the
        # archive. patch_directory and patch_url stay unsupported: this
        # checker does not fetch a second archive.
        unsupported = sorted(key for key in section
                             if key not in ARCHIVE_KEYS and key != "diff_files")
        if unsupported:
            raise WrapError(f"{path}: unsupported wrap-file keys {', '.join(unsupported)}")
        digest = section["source_hash"].strip().lower()
        if not SHA256.fullmatch(digest):
            raise WrapError(f"{path}: source_hash is not a SHA-256 digest")
        return {"name": name, "kind": "archive", "url": section["source_url"].strip(),
                "filename": section["source_filename"].strip(), "source_hash": digest,
                "directory": section["directory"].strip(),
                "diff_files": [item.strip() for item in section.get("diff_files", "").split(",")
                               if item.strip()]}
    if "wrap-git" not in parser:
        raise WrapError(f"{path} is neither a wrap-git nor a wrap-file wrap")
    section = parser["wrap-git"]
    return {"name": name, "url": section["url"], "revision": section["revision"],
            "directory": section.get("directory", name),
            "patch_directory": section.get("patch_directory", ""),
            "diff_files": [item.strip() for item in section.get("diff_files", "").split(",")
                           if item.strip()]}


def is_checkout(directory: Path) -> bool:
    return directory.is_dir() and not directory.is_symlink() and (directory / ".git").exists()


def populate(directory: Path, wrap: dict[str, str]) -> None:
    if directory.is_symlink():
        directory.unlink()
    elif directory.is_dir():
        if any(directory.iterdir()):
            raise WrapError(f"{directory} is not empty and is not a checkout; not touching it")
        directory.rmdir()
    directory.mkdir(parents=True)
    try:
        git(directory, "init", "-q")
        git(directory, "remote", "add", "origin", wrap["url"])
        git(directory, "fetch", "-q", "--depth", "1", "origin", wrap["revision"])
        git(directory, "checkout", "-q", "--detach", "FETCH_HEAD")
        if not FULL_SHA.match(wrap["revision"]):
            # A tag or branch fetched by name leaves no local ref; keep the
            # commit it named so a later check resolves the same revision.
            git(directory, "update-ref", f"refs/wrap/{wrap['revision']}", "HEAD")
    except WrapError:
        shutil.rmtree(directory, ignore_errors=True)
        raise


def expected_commit(directory: Path, revision: str) -> str:
    if FULL_SHA.match(revision):
        return revision
    for name in (revision, f"refs/wrap/{revision}"):
        try:
            return git(directory, "rev-parse", f"{name}^{{commit}}")
        except WrapError:
            continue
    raise WrapError(f"wrap revision {revision} cannot be resolved in {directory}")


def prepare_overlay(source: Path, directory: Path, wrap: dict[str, str],
                    populate_missing: bool) -> dict:
    """Install and verify the wrap's local packagefiles without replacing edits."""
    name = wrap.get("patch_directory")
    if not name:
        return {}
    packagefiles = source / "subprojects/packagefiles"
    overlay = packagefiles / name
    if not overlay.is_dir() or not overlay.resolve().is_relative_to(packagefiles.resolve()):
        raise WrapError(f"invalid patch_directory {name!r}")
    files = {}
    pending = []
    for path in sorted(overlay.rglob("*")):
        relative = path.relative_to(overlay)
        if path.is_symlink() or ".git" in relative.parts:
            raise WrapError(f"invalid overlay path {path}")
        if not path.is_file():
            continue
        target = directory / relative
        content = path.read_bytes()
        files[str(relative)] = hashlib.sha256(content).hexdigest()
        if target.is_symlink() or not target.resolve().is_relative_to(directory.resolve()):
            raise WrapError(f"overlay destination escapes its checkout: {target}")
        if target.exists():
            if not target.is_file() or target.read_bytes() != content:
                raise WrapError(f"overlay destination differs: {target}; not replacing it")
        elif not populate_missing:
            raise WrapError(f"overlay destination is missing: {target}")
        else:
            pending.append((path, target))
    for path, target in pending:
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target)
    return {"overlay": {"directory": name, "files_sha256": files}}


def apply_diff_files(source: Path, directory: Path, wrap: dict) -> dict:
    """Apply the wrap's diff_files from subprojects/packagefiles, as meson does.

    A patch that is already in the checkout (a second run over the same
    worktree) is accepted when it applies in reverse; any other failure is
    an error, so a stale patch is never silently skipped.
    """
    files = wrap.get("diff_files") or []
    if not files:
        return {}
    packagefiles = (source / "subprojects/packagefiles").resolve()
    # Patch paths belong to the dependency, including an archive nested in
    # the parent checkout. Repository discovery must stop at its boundary.
    patch_env = dict(os.environ, GIT_CEILING_DIRECTORIES=str(directory.resolve().parent))
    applied = {}
    for name in files:
        path = (packagefiles / name).resolve()
        if not path.is_file() or not path.is_relative_to(packagefiles):
            raise WrapError(f"invalid diff_files entry {name!r} for wrap {wrap['name']}")
        check = subprocess.run(["git", "-C", str(directory), "apply", "--check", str(path)],
                               capture_output=True, text=True, env=patch_env)
        if check.returncode == 0:
            git(directory, "apply", str(path), env=patch_env)
        else:
            reverse = subprocess.run(["git", "-C", str(directory), "apply", "--reverse",
                                      "--check", str(path)], capture_output=True, text=True,
                                     env=patch_env)
            if reverse.returncode != 0:
                raise WrapError(f"diff_files {name} of wrap {wrap['name']} does not apply to "
                                f"{directory}: {check.stderr.strip()}")
        applied[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    return {"diff_files": applied}


def file_sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fetch_archive(wrap: dict, cache: Path) -> None:
    """Download the wrap's archive; keep it only when it has the declared hash."""
    cache.parent.mkdir(parents=True, exist_ok=True)
    partial = cache.with_name(cache.name + ".part")
    try:
        with urllib.request.urlopen(wrap["url"], timeout=300) as response, \
                partial.open("wb") as stream:
            shutil.copyfileobj(response, stream)
        actual = file_sha256(partial)
        if actual != wrap["source_hash"]:
            raise WrapError(f"{wrap['url']} hashes to {actual}, but {wrap['name']}.wrap "
                            f"names {wrap['source_hash']}")
        partial.replace(cache)
    except (OSError, urllib.error.URLError, ValueError) as error:
        raise WrapError(f"cannot fetch {wrap['url']}: {error}") from error
    finally:
        partial.unlink(missing_ok=True)


def archive_with_diffs_matches(source: Path, wrap: dict, directory: Path, cache: Path) -> bool:
    """Whether directory is the archive with the wrap's diff_files already applied."""
    prefix = wrap["directory"] + "/"
    try:
        with tempfile.TemporaryDirectory() as tmp, tarfile.open(cache) as bundle:
            root = Path(tmp)
            members = [member for member in bundle if not member.isdir()]
            bundle.extractall(root, members=members, filter="data")
            patched = root / wrap["directory"]
            apply_diff_files(source, patched, wrap)
            relative_files = {
                Path(member.name).relative_to(wrap["directory"])
                for member in members
                if member.name.startswith(prefix) and (member.isfile() or member.issym())
            }
            relative_files.update(
                path.relative_to(patched) for path in patched.rglob("*")
                if path.is_file() or path.is_symlink()
            )
            for relative in relative_files:
                found = directory / relative
                expected = patched / relative
                if expected.is_symlink():
                    if not found.is_symlink() or found.readlink() != expected.readlink():
                        return False
                elif expected.is_file():
                    if (found.is_symlink() or not found.is_file()
                            or found.read_bytes() != expected.read_bytes()):
                        return False
                elif found.exists() or found.is_symlink():
                    return False
    except (OSError, tarfile.TarError, WrapError):
        return False
    return True


def ensure_archive(source: Path, wrap: dict, populate_missing: bool) -> dict:
    """The wrap's hashed archive and a directory that holds its members unchanged."""
    name = wrap["name"]
    subprojects = source / "subprojects"
    directory = subprojects / wrap["directory"]
    if Path(wrap["filename"]).name != wrap["filename"] or \
            Path(wrap["directory"]).name != wrap["directory"]:
        raise WrapError(f"{name}.wrap names a path outside subprojects")
    cache = subprojects / "packagecache" / wrap["filename"]
    if not cache.is_file():
        if not populate_missing:
            raise WrapError(f"{cache} is absent")
        fetch_archive(wrap, cache)
    actual = file_sha256(cache)
    if actual != wrap["source_hash"]:
        raise WrapError(f"{cache} hashes to {actual}, but {name}.wrap names "
                        f"{wrap['source_hash']}; not replacing it")
    prefix = wrap["directory"] + "/"
    try:
        with tarfile.open(cache) as bundle:
            commit = bundle.pax_headers.get("comment", "")
            members = [member for member in bundle if not member.isdir()]
            outside = sorted(member.name for member in members
                             if not member.name.startswith(prefix))
            if outside:
                raise WrapError(f"{cache} has members outside {prefix}: {', '.join(outside[:5])}")
            if not any(member.isfile() for member in members):
                raise WrapError(f"{cache} contains no files")
            if directory.is_symlink() or (directory.exists() and not directory.is_dir()):
                raise WrapError(f"{directory} is not a directory; not touching it")
            if not directory.exists():
                if not populate_missing:
                    raise WrapError(f"{directory} is not extracted from {cache.name}")
                bundle.extractall(subprojects, members=members, filter="data")
            differing = []
            for member in members:
                target = subprojects / member.name
                if member.issym():
                    same = target.is_symlink() and str(target.readlink()) == member.linkname
                elif member.isfile():
                    same = (target.is_file() and not target.is_symlink()
                            and hashlib.sha256(target.read_bytes()).hexdigest()
                            == hashlib.sha256(bundle.extractfile(member).read()).hexdigest())
                else:
                    raise WrapError(f"{cache} member {member.name} is neither a file nor a link")
                if not same:
                    differing.append(member.name)
    except (OSError, tarfile.TarError) as error:
        raise WrapError(f"archived wrap {name}: {error}") from error
    diffs = wrap.get("diff_files") or []
    applied = {}
    if differing and not (diffs and archive_with_diffs_matches(source, wrap, directory, cache)):
        raise WrapError(f"subprojects/{wrap['directory']} of {source} differs from "
                        f"{cache.name} in {len(differing)} members, first "
                        f"{differing[0]}; not replacing it")
    if diffs and not differing:
        applied = apply_diff_files(source, directory, wrap).get("diff_files", {})
    elif diffs:
        applied = {item: hashlib.sha256((source / "subprojects/packagefiles" / item)
                                        .read_bytes()).hexdigest()
                   for item in diffs}
    record = {"name": name, "url": wrap["url"], "source_hash": wrap["source_hash"],
              "directory": wrap["directory"],
              "archive": {"path": str(cache), "sha256": actual, "members": len(members)}}
    if applied:
        record["diff_files"] = applied
    if FULL_SHA.fullmatch(commit):
        # git archive stores the commit it packed in the pax global header.
        record["revision"] = record["head"] = commit
    return record


def verify_archive(source: Path,
 directory: Path, wrap: dict[str, str],
                   archive: Path) -> tuple[str, dict]:
    """Verify a standalone dependency or its subtree in a compound source archive."""
    from package_native_runtime import checkout_commit, require_commit_id
    from stage_native_source import archive_provenance, verify

    metadata = archive_provenance(archive)
    prefix = directory.relative_to(source).as_posix() + "/"
    subprojects = metadata.get("subprojects", {})
    if not isinstance(subprojects, dict):
        raise ValueError("archive subprojects metadata must be a mapping")
    with tarfile.open(archive, "r:gz") as bundle:
        subtree_present = any(member.isfile() and member.name.startswith(prefix)
                              for member in bundle)
    if prefix not in subprojects and not subtree_present:
        return checkout_commit(directory, archive), {}
    if prefix not in subprojects:
        raise ValueError(f"compound archive does not declare {prefix}")
    declared_revision = subprojects[prefix]
    if not isinstance(declared_revision, str):
        raise ValueError(f"compound archive revision for {prefix} must be a string")
    head = require_commit_id(declared_revision)
    if head != wrap["revision"]:
        raise ValueError(f"compound archive declares {prefix} at {head}, "
                         f"but its wrap names {wrap['revision']}")
    source_revision = require_commit_id(metadata.get("source_revision", ""))
    if not subtree_present:
        raise ValueError(f"compound archive has no files for {prefix}")
    verify(archive, source)
    return head, {"source_revision": source_revision, "subdirectory": prefix}


def ensure(source: Path, names=DEFAULT_WRAPS, populate_missing: bool = True,
           archives: dict[str, Path] | None = None) -> list[dict]:
    """Return one record per wrap; raise WrapError on a missing or different checkout."""
    source = Path(source)
    names = tuple(names)
    archives = archives or {}
    if unknown := set(archives) - set(names):
        raise WrapError(f"archives supplied for unrequested wraps: {sorted(unknown)}")
    records = []
    for name in names:
        wrap = read_wrap(source, name)
        directory = source / "subprojects" / wrap["directory"]
        if wrap.get("kind") == "archive":
            if name in archives:
                raise WrapError(f"wrap {name} names its own archive; none may be supplied")
            records.append(ensure_archive(source, wrap, populate_missing))
            continue
        if name in archives:
            archive = Path(archives[name]).resolve()
            if not FULL_SHA.fullmatch(wrap["revision"]):
                raise WrapError(f"archived wrap {name} requires a full commit revision")
            try:
                head, archive_source = verify_archive(source, directory, wrap, archive)
            except (OSError, ValueError, tarfile.TarError) as error:
                raise WrapError(f"archived wrap {name}: {error}") from error
            if head != wrap["revision"]:
                raise WrapError(f"archived wrap {name} is at {head}, but its wrap names {wrap['revision']}")
            with archive.open("rb") as stream:
                checksum = hashlib.file_digest(stream, "sha256").hexdigest()
            records.append({"name": name, "url": wrap["url"],
                            "revision": wrap["revision"], "head": head,
                            "archive": {"path": str(archive), "sha256": checksum,
                                        **archive_source},
                            **prepare_overlay(source, directory, wrap, populate_missing),
                            **apply_diff_files(source, directory, wrap)})
            continue
        if not is_checkout(directory):
            if not populate_missing:
                raise WrapError(f"{directory} is not a populated checkout of {wrap['url']}")
            populate(directory, wrap)
        head = git(directory, "rev-parse", "HEAD")
        want = expected_commit(directory, wrap["revision"])
        if head != want:
            raise WrapError(
                f"subprojects/{wrap['directory']} of {source} is at {head}, but "
                f"{name}.wrap names {wrap['revision']} ({want}); check out the wrap "
                f"revision or remove the directory so it is fetched again")
        records.append({"name": name, "url": wrap["url"], "revision": wrap["revision"],
                        "head": head,
                        **prepare_overlay(source, directory, wrap, populate_missing),
                        **apply_diff_files(source, directory, wrap)})
    return records


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--wrap", action="append", dest="wraps")
    parser.add_argument("--no-populate", action="store_true")
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    try:
        records = ensure(args.source, args.wraps or DEFAULT_WRAPS, not args.no_populate)
    except WrapError as error:
        print(f"source_wraps: {error}", file=sys.stderr)
        return 1
    text = json.dumps(records, indent=2) + "\n"
    if args.json:
        args.json.write_text(text)
    print(text, end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
