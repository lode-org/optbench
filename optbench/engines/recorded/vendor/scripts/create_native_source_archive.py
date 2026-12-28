#!/usr/bin/env python3
"""Archive committed GP sources and the selected pinned subprojects together."""
import argparse
import re
import configparser
from contextlib import contextmanager
import hashlib
import io
import json
from pathlib import Path
import subprocess
import tarfile
import tempfile


def revision(path, ref=None):
    if ref is not None:
        return subprocess.check_output(
            ["git", "-C", str(path), "rev-parse", "--verify",
             "--end-of-options", ref + "^{commit}"], text=True,
        ).strip()
    if subprocess.check_output(
        ["git", "-C", str(path), "status", "--porcelain", "--untracked-files=no"],
        text=True,
    ).strip():
        raise ValueError(f"tracked changes are not committed: {path}")
    return subprocess.check_output(
        ["git", "-C", str(path), "rev-parse", "HEAD"], text=True
    ).strip()


def committed_file(source, sha, path):
    return subprocess.check_output(["git", "-C", str(source), "show", sha + ":" + path])


def package_path(name):
    path = Path(name)
    if path.is_absolute() or ".." in path.parts:
        raise ValueError(f"package file must stay inside subprojects/packagefiles: {name}")
    return "subprojects/packagefiles/" + path.as_posix()


@contextmanager
def git_archive(path, sha, *, buffered=False):
    """Keep a Git tar archive in an owned, seekable temporary file."""
    command = ["git", "-C", str(path), "archive", "--format=tar", sha]
    with tempfile.TemporaryFile() as stream:
        if buffered:
            stream.write(subprocess.check_output(command))
        else:
            subprocess.run(command, stdout=stream, check=True)
        stream.seek(0)
        yield stream


@contextmanager
def patched_archive_stream(source, source_sha, child, child_sha, wrap, *, buffered=False):
    """Apply committed Meson overlays and own their archive stream."""
    with git_archive(child, child_sha, buffered=buffered) as data:
        patches = [name.strip() for name in wrap.get("diff_files", "").split(",") if name.strip()]
        overlay = wrap.get("patch_directory")
        if not patches and not overlay:
            yield data, []
            return
        records = []
        with tempfile.TemporaryDirectory(prefix="gpr-native-subproject-") as directory:
            with tarfile.open(fileobj=data, mode="r:") as archive:
                archive.extractall(directory, filter="data")
            if overlay:
                path = package_path(overlay)
                with git_archive(source, source_sha + ":" + path, buffered=buffered) as tree:
                    with tarfile.open(fileobj=tree, mode="r:") as archive:
                        archive.extractall(directory, filter="data")
                    tree.seek(0)
                    digest = hashlib.file_digest(tree, "sha256").hexdigest()
                records.append({"patch_directory": path, "sha256": digest})
            for name in patches:
                path = package_path(name)
                patch = committed_file(source, source_sha, path)
                subprocess.run(["git", "apply", "--"], input=patch, cwd=directory, check=True)
                records.append({"diff_file": path, "sha256": hashlib.sha256(patch).hexdigest()})
            timestamp = int(subprocess.check_output(
                ["git", "-C", str(source), "show", "-s", "--format=%ct", source_sha], text=True
            ))
            def metadata(entry):
                entry.uid = entry.gid = 0
                entry.uname = entry.gname = ""
                entry.mtime = timestamp
                return entry
            with tempfile.TemporaryFile() as result:
                with tarfile.open(fileobj=result, mode="w:") as archive:
                    for path in sorted(Path(directory).rglob("*")):
                        archive.add(path, arcname=path.relative_to(directory), recursive=False, filter=metadata)
                result.seek(0)
                yield result, records


def patched_archive(source, source_sha, child, child_sha, wrap, *, stream=False):
    """Return archive bytes, or an owned stream context when requested."""
    archive = patched_archive_stream(source, source_sha, child, child_sha, wrap, buffered=not stream)
    if stream:
        return archive
    with archive as (data, records):
        return data.read(), records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--subproject", action="append", default=[], metavar="NAME[=PATH]",
        help="include a pinned dependency from subprojects/NAME or an existing checkout",
    )
    parser.add_argument("--revision", help="archive an explicit commit while preserving worktree edits")
    args = parser.parse_args()
    source = args.source.resolve()
    roots = [(source, "", revision(source, args.revision))]
    wraps = {}
    for specification in args.subproject:
        name, separator, path = specification.partition("=")
        if Path(name).name != name or name in (".", ".."):
            raise ValueError("a subproject must be a direct child")
        if separator and not path:
            raise ValueError("a subproject checkout path must not be empty")
        child = Path(path).expanduser().resolve() if separator else source / "subprojects" / name
        wrap = configparser.ConfigParser()
        wrap.read_string(subprocess.check_output(
            ["git", "-C", str(source), "show",
             roots[0][2] + ":subprojects/" + name + ".wrap"], text=True,
        ))
        wrap_revision = wrap["wrap-git"]["revision"]
        child_ref = wrap_revision if args.revision is not None else None
        child_revision = revision(child, child_ref)
        # A wrap may name a tag or branch; compare the commit it resolves to.
        expected = wrap_revision if re.fullmatch(r"[0-9a-f]{40}", wrap_revision) else revision(child, wrap_revision)
        if expected != child_revision:
            raise ValueError(f"subproject revision differs from wrap: {name}")
        prefix = "subprojects/" + name + "/"
        roots.append((child, prefix, child_revision))
        wraps[prefix] = wrap["wrap-git"]
    manifest = {"source_revision": roots[0][2],
                "subprojects": {prefix: sha for _, prefix, sha in roots[1:]},
                "subproject_patches": {}}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(args.output, "w:gz", pax_headers={"comment": roots[0][2]}) as target:
        for path, prefix, sha in roots:
            with patched_archive(source, roots[0][2], path, sha, wraps.get(prefix, {}), stream=True) as (data, patches):
                if patches:
                    manifest["subproject_patches"][prefix] = patches
                with tarfile.open(fileobj=data, mode="r:") as archive:
                    for entry in archive:
                        payload = archive.extractfile(entry) if entry.isfile() else None
                        entry.name = prefix + entry.name
                        target.addfile(entry, payload)
        data = (json.dumps(manifest, indent=2) + "\n").encode()
        entry = tarfile.TarInfo("source-provenance.json")
        entry.size = len(data)
        target.addfile(entry, io.BytesIO(data))
    manifest["archive_sha256"] = hashlib.file_digest(args.output.open("rb"), "sha256").hexdigest()
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
