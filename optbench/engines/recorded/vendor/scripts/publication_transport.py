#!/usr/bin/env python3
"""Verify records whose private paths were rewritten for publication."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re


def sha256(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            value.update(block)
    return value.hexdigest()


def _digest(value: str) -> bool:
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value) is not None


class PublicationTransport:
    """A payload manifest authenticated by independently obtained release metadata."""

    def __init__(self, manifest: Path, expected_sha256: str):
        if not _digest(expected_sha256):
            raise ValueError(
                "publication manifest SHA-256 must have 64 lowercase hex digits"
            )
        raw = manifest.read_bytes()
        if hashlib.sha256(raw).hexdigest() != expected_sha256:
            raise ValueError("publication manifest checksum mismatch")
        data = json.loads(raw)
        if (
            not isinstance(data, dict)
            or data.get("format_version") != 1
            or not isinstance(data.get("files"), dict)
        ):
            raise ValueError("unsupported publication manifest")
        self.root = manifest.resolve().parent
        self.files = data["files"]

    def _entry(self, path: Path) -> dict:
        try:
            relative = path.resolve().relative_to(self.root).as_posix()
        except ValueError as error:
            raise ValueError("record lies outside the publication payload") from error
        entry = self.files.get(relative)
        if not isinstance(entry, dict):
            raise ValueError("record is absent from the publication manifest")
        return entry

    def verify_published(self, path: Path) -> str:
        """Check metadata before it supplies record boundaries and checksums."""
        entry = self._entry(path)
        actual = sha256(path)
        self.verify(path, entry.get("original_sha256", entry.get("sha256")), actual)
        return actual

    def verify(self, path: Path, recorded_sha256: str, actual_sha256: str) -> None:
        entry = self._entry(path)
        shipped = entry.get("sha256")
        original = entry.get("original_sha256", shipped)
        if not _digest(shipped) or not _digest(original):
            raise ValueError("publication record has an invalid checksum")
        if original != recorded_sha256:
            raise ValueError("publication record names a different original checksum")
        if shipped != actual_sha256 or entry.get("bytes") != path.stat().st_size:
            raise ValueError("published record checksum or size mismatch")


def verify_digest(
    path: Path,
    recorded_sha256: str,
    transport: PublicationTransport | None = None,
) -> str:
    """Check exact bytes or a change recorded in an authenticated payload manifest."""
    actual = sha256(path)
    if transport is None:
        if actual != recorded_sha256:
            raise ValueError("raw record checksum mismatch")
    else:
        transport.verify(path, recorded_sha256, actual)
    return actual


def add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--transport-manifest",
        type=Path,
        help="MANIFEST.json of a publication payload containing the input records",
    )
    parser.add_argument(
        "--transport-sha256",
        help="manifest SHA-256 from trusted release metadata, obtained independently",
    )


def from_arguments(args: argparse.Namespace) -> PublicationTransport | None:
    if args.transport_manifest is None and args.transport_sha256 is None:
        return None
    if args.transport_manifest is None or args.transport_sha256 is None:
        raise ValueError(
            "both --transport-manifest and --transport-sha256 are required"
        )
    return PublicationTransport(args.transport_manifest, args.transport_sha256)
