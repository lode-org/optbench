#!/usr/bin/env python3
"""Stamp limits and stop.kind onto finished public-GP JSON.

Safe to rerun. Leaves calls, ok, converged, and error unchanged.
Skips a file that is not one of the public-GP engines.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

from public_gp_runtime import _LIMITS, apply_run_accounting


def annotate(path: Path) -> str | None:
    try:
        rec = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return None
    if not isinstance(rec, dict) or rec.get("engine") not in _LIMITS:
        return None
    calls = rec.get("calls")
    error = rec.get("error")
    ok = rec.get("ok")
    apply_run_accounting(rec)
    if rec.get("calls") != calls or rec.get("error") != error or rec.get("ok") != ok:
        raise SystemExit(f"accounting changed a measured field in {path}")
    path.write_text(json.dumps(rec, indent=2) + "\n")
    return rec["stop"]["kind"]


def main(argv: list[str]) -> int:
    roots = [Path(arg) for arg in argv] or [Path(".")]
    stamped = 0
    for root in roots:
        if not root.exists():
            print(f"missing\t{root}")
            continue
        files = [root] if root.is_file() else sorted(root.rglob("*.json"))
        for path in files:
            kind = annotate(path)
            if kind is None:
                continue
            print(f"{kind}\t{path}")
            stamped += 1
    print(f"annotated {stamped}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
