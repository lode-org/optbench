#!/usr/bin/env python3
"""List the running, failed, and slow cells of native boards.

    python scripts/board_cells.py results/elja-native-<sha>-* [--slow-minutes 30]
"""
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path


def describe(board: Path, slow_minutes: float):
    now = time.time()
    rows = []
    for result in sorted(board.glob("*/*/result.json")):
        try:
            d = json.loads(result.read_text())
        except json.JSONDecodeError:
            continue
        cell = result.parent
        label = d["case"]["label"]
        status = d.get("status")
        if status == "running":
            stage = "dimer" if (cell / "saddle" / "gprd.log").exists() else "band"
            elapsed = (now - cell.stat().st_ctime) / 60
            rows.append(f"  running {label} stage={stage} elapsed_min={elapsed:.0f}")
        elif not d.get("passed"):
            validation = d.get("validation") or {}
            identity = d.get("identity") or {}
            rows.append(
                f"  FAILED {label} calls={d.get('search_calls')} "
                f"wall_min={(d.get('search_wall_s') or 0) / 60:.0f} "
                f"nimag={validation.get('n_imaginary')} "
                f"dE={identity.get('delta_eV')} err={d.get('error')}"
            )
        else:
            wall = d.get("search_wall_s") or 0
            if wall > 60 * slow_minutes:
                rows.append(
                    f"  passed-slow {label} calls={d.get('search_calls')} "
                    f"wall_min={wall / 60:.0f}"
                )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("boards", nargs="+", type=Path)
    parser.add_argument("--slow-minutes", type=float, default=30.0)
    args = parser.parse_args()
    for board in args.boards:
        print(f"== {board.name}")
        for row in describe(board, args.slow_minutes):
            print(row)


if __name__ == "__main__":
    main()
