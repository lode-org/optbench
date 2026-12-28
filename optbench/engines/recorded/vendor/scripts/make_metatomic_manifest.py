#!/usr/bin/env python3
"""Derive a native campaign manifest that runs every cell on one metatomic model."""

import argparse
import hashlib
import json
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True, help="UMA manifest to derive from")
    parser.add_argument("--data", type=Path, required=True, help="campaign data root")
    parser.add_argument("--model", required=True, help="metatomic model, relative to the data root")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    manifest = json.loads(args.base.read_text())
    model = args.data / args.model
    with model.open("rb") as stream:
        checksum = hashlib.file_digest(stream, "sha256").hexdigest()
    manifest["potential"] = "metatomic"
    for cell in manifest["cells"]:
        cell["model"] = args.model
        cell["sha256"] = checksum
    args.output.write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"cells": len(manifest["cells"]), "model": args.model, "sha256": checksum}))


if __name__ == "__main__":
    main()
