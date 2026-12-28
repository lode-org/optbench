#!/usr/bin/env python3
"""Write a board manifest: a committed manifest with declared top-level overrides.

usage: native_board_manifest.py --base BASE.json [--set KEY=JSON ...] [--runtime-record PACKAGE.json] --out OUT.json

Only keys the base manifest already has, or the execution settings
(linalg_threads, kernel_threads, oracle_device, the extra driver
arguments), may be overridden, so a typo
fails here and not as a silently ignored setting. The cell list is never
touched.
"""

import argparse
import json
from pathlib import Path


# Execution settings the launcher reads with a default, so a base manifest
# may omit them.
OPTIONAL_KEYS = {"linalg_threads", "kernel_threads", "oracle_device",
                 "band_extra_args", "dimer_extra_args", "openblas_thread_timeout"}


def apply_overrides(manifest: dict, overrides: dict) -> dict:
    result = dict(manifest)
    for key, value in overrides.items():
        if key == "cells":
            raise ValueError("the cell list cannot be overridden")
        if key not in manifest and key not in OPTIONAL_KEYS:
            raise ValueError("override %r is not a setting of the base manifest" % key)
        result[key] = value
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--set", action="append", default=[], metavar="KEY=JSON")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--runtime-record", type=Path)
    args = parser.parse_args()
    manifest = json.loads(args.base.read_text())
    overrides = {}
    for item in args.set:
        key, _, raw = item.partition("=")
        overrides[key] = json.loads(raw)
    result = apply_overrides(manifest, overrides)
    if args.runtime_record:
        runtime = json.loads(args.runtime_record.read_text())["runtime"]
        if not isinstance(runtime, str) or not runtime:
            raise ValueError("package runtime must be a nonempty path")
        for key in ("band_extra_args", "dimer_extra_args"):
            if key in result:
                result[key] = [argument.replace("{build}", runtime)
                               for argument in result[key]]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
