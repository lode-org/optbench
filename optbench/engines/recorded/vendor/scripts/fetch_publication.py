#!/usr/bin/env python3
"""Fetch the pinned Zenodo scientific archive and check its SHA-256."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import tempfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fetch(url, output, expected_sha256):
    output = Path(output)
    if output.exists():
        if checksum(output) != expected_sha256:
            raise ValueError(f"Existing archive checksum differs: {output}")
        return output
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="publication-download-", dir=output.parent) as tmp:
        partial = Path(tmp) / "payload"
        digest = hashlib.sha256()
        with urllib.request.urlopen(url, timeout=120) as source, partial.open("wb") as target:
            while block := source.read(1024 * 1024):
                target.write(block)
                digest.update(block)
        if digest.hexdigest() != expected_sha256:
            raise ValueError("Downloaded archive checksum differs from the publication manifest")
        try:
            os.link(partial, output)
        except FileExistsError:
            if checksum(output) != expected_sha256:
                raise ValueError(f"Concurrent archive checksum differs: {output}") from None
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--extract", type=Path)
    args = parser.parse_args()
    record = json.loads((ROOT / "analysis/publication/zenodo-record.json").read_text())
    archive = record["archive"]
    output = args.output or ROOT / "results" / archive["filename"]
    fetch(archive["url"], output, archive["sha256"])
    result = {"archive": str(output), "sha256": archive["sha256"], "doi": record["doi"]}
    if args.extract:
        from package_publication import verify
        result["verification"] = verify(output, args.extract)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
