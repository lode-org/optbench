#!/usr/bin/env python3
"""Update changed archive members directly in the native source checkout."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import tarfile



def archive_provenance(archive, expected_revision=None):
    """Recover the source identity and reject conflicting archive declarations."""
    with tarfile.open(archive, "r:gz") as bundle:
        metadata = {}
        try:
            member = bundle.getmember("source-provenance.json")
        except KeyError:
            pass
        else:
            if not member.isfile():
                raise ValueError("source provenance must be a regular file")
            with bundle.extractfile(member) as stream:
                metadata = json.load(stream)
        declarations = [value for value in
                        (metadata.get("source_revision"), bundle.pax_headers.get("comment"),
                         expected_revision) if value is not None]
        if any(not isinstance(value, str) or not re.fullmatch(r"[0-9a-f]{40}", value)
               for value in declarations):
            raise ValueError("source revision must be a full commit identity")
        if len(set(declarations)) > 1:
            raise ValueError("source archive revision does not match its declared identity")
        if declarations:
            metadata["source_revision"] = declarations[0]
        return metadata


def archive_file_hashes(archive):
    with tarfile.open(archive, "r:gz") as bundle:
        return {
            member.name: hashlib.file_digest(bundle.extractfile(member), "sha256").hexdigest()
            for member in bundle if member.isfile()
        }


def verify(archive, source_root):
    """Reject archive members changed during a native compilation."""
    source_root = Path(source_root).resolve()
    checked = 0
    with tarfile.open(archive, "r:gz") as bundle:
        for original in bundle:
            member = tarfile.data_filter(original, str(source_root))
            destination = source_root / member.name
            if member.isdir():
                matches = destination.is_dir()
            elif member.issym():
                matches = destination.is_symlink() and os.readlink(destination) == member.linkname
            elif member.isfile():
                matches = destination.is_file() and not destination.is_symlink()
                if matches:
                    with bundle.extractfile(member) as expected, destination.open("rb") as actual:
                        matches = (hashlib.file_digest(expected, "sha256").digest() ==
                                   hashlib.file_digest(actual, "sha256").digest())
                checked += 1
            else:
                raise ValueError(f"unsupported archive member: {member.name}")
            if not matches:
                raise ValueError(f"staged source differs from archive: {member.name}")
    return checked


def stage(archive, source_root, previous_archive=None, *, previous_hashes=None):
    source_root = Path(source_root).resolve()
    source_root.mkdir(parents=True, exist_ok=True)
    if previous_hashes is None and previous_archive is not None:
        previous_hashes = archive_file_hashes(previous_archive)
    changed = 0
    with tarfile.open(archive, "r:gz") as bundle:
        for original in bundle:
            member = tarfile.data_filter(original, str(source_root))
            destination = source_root / member.name
            if member.isdir():
                destination.mkdir(parents=True, exist_ok=True)
                continue
            destination.parent.mkdir(parents=True, exist_ok=True)
            if member.issym():
                if destination.is_symlink() and os.readlink(destination) == member.linkname:
                    continue
                if destination.exists() or destination.is_symlink():
                    raise ValueError(f"archive changes existing file type: {member.name}")
                destination.symlink_to(member.linkname)
                changed += 1
                continue
            if not member.isfile():
                raise ValueError(f"unsupported archive member: {member.name}")
            if destination.is_symlink():
                raise ValueError(f"archive replaces symbolic link: {member.name}")
            with bundle.extractfile(member) as content:
                data = content.read()
            revision_changed = (previous_hashes is not None and
                                previous_hashes.get(member.name) != hashlib.sha256(data).hexdigest())
            # Revision changes invalidate compiled objects even when a transfer
            # preserves an older timestamp on matching source bytes.
            if revision_changed or not destination.exists() or destination.read_bytes() != data:
                destination.write_bytes(data)
                changed += 1
            permissions = original.mode & 0o777
            if destination.stat().st_mode & 0o777 != permissions:
                destination.chmod(permissions)
    return changed


def write_build_state(state_path, state):
    state_path = Path(state_path)
    state_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = state_path.with_suffix(state_path.suffix + ".new")
    with temporary.open("w") as stream:
        json.dump(state, stream, sort_keys=True)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(state_path)


def stage_for_build(archive, source_root, state_path, previous_archive=None):
    """Invalidate objects against the inputs compiled in the shared build tree."""
    state_path = Path(state_path)
    if state_path.exists():
        state = json.loads(state_path.read_text())
        previous_hashes = state["files"] if state["status"] == "complete" else {}
    else:
        previous_hashes = (archive_file_hashes(previous_archive)
                           if previous_archive is not None else {})
    # An interrupted compilation can leave objects from several input revisions.
    # Its successor must invalidate every archived input.
    write_build_state(state_path, {"status": "building"})
    return stage(archive, source_root, previous_hashes=previous_hashes)


def record_built(archive, state_path):
    """Record only the inputs of a successful, verified compilation."""
    write_build_state(state_path, {
        "status": "complete",
        "files": archive_file_hashes(archive),
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("source_root", type=Path)
    parser.add_argument("--previous-archive", type=Path,
                        help="source archive used to compile the existing native objects")
    parser.add_argument("--verify", action="store_true",
                        help="check staged source bytes without changing any file")
    parser.add_argument("--build-state", type=Path,
                        help="input journal belonging to the shared build directory")
    parser.add_argument("--record-built", action="store_true",
                        help="verify source and record a successfully compiled input")
    args = parser.parse_args()
    if args.record_built:
        if args.build_state is None:
            parser.error("--record-built requires --build-state")
        verify(args.archive, args.source_root)
        record_built(args.archive, args.build_state)
        return
    if args.verify:
        print(f"Verified {verify(args.archive, args.source_root)} source files")
    elif args.build_state is not None:
        changed = stage_for_build(args.archive, args.source_root,
                                  args.build_state, args.previous_archive)
        print(f"Updated {changed} source files against compiled inputs")
    else:
        print(f"Updated {stage(args.archive, args.source_root, args.previous_archive)} source files")


if __name__ == "__main__":
    main()
