#!/usr/bin/env python3
"""Run one recorded binary search and keep its log."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Recorded binary search.")
    parser.add_argument("--binary", required=True)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--record", type=Path, required=True)
    parser.add_argument("rest", nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    rest = list(args.rest)
    if rest and rest[0] == "--":
        rest = rest[1:]
    args.log.parent.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    with args.log.open("w", encoding="utf-8") as stream:
        done = subprocess.run([args.binary, *rest], stdout=stream, stderr=subprocess.STDOUT)
    record = {
        "ok": done.returncode == 0,
        "returncode": done.returncode,
        "wall_s": round(time.monotonic() - started, 6),
        "log": str(args.log),
    }
    args.record.parent.mkdir(parents=True, exist_ok=True)
    args.record.write_text(json.dumps(record, indent=2) + chr(10), encoding="utf-8")
    return done.returncode


if __name__ == "__main__":
    sys.exit(main())
