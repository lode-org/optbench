# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
#!/usr/bin/env python3
"""Join the Hermes cells into one table and a per-arm summary.

Counts state how many cells an average is taken over, so an arm that
finishes fewer cells cannot look cheaper by averaging over only the
easy ones.
"""

import argparse
import csv
import json
import statistics
from pathlib import Path

FIELDS = [
    "arm",
    "label",
    "ok",
    "converged",
    "calls",
    "wall_s",
    "saddle_energy_eV",
    "reason",
]


def load(root: Path):
    rows = []
    for result in sorted(root.glob("*/*/result.json")):
        # An arm directory is named for its arm and nothing else. Cells
        # set aside mid-campaign -- runs against packages later shown to
        # be invalid, say -- are parked as <arm>.<why>, and a glob that
        # treats those as arms folds retired failures back in: a clean
        # 27/27 reports as 33/48. Anything carrying a suffix is not an
        # arm.
        if "." in result.parent.parent.name:
            continue
        with result.open() as fh:
            record = json.load(fh)
        rows.append({field: record.get(field) for field in FIELDS})
    return rows


def summarize(rows):
    per_arm = {}
    for row in rows:
        arm = per_arm.setdefault(
            row["arm"],
            {"cells": 0, "ok": 0, "converged": 0, "calls": [], "wall": []},
        )
        arm["cells"] += 1
        if row["ok"]:
            arm["ok"] += 1
            if row["converged"]:
                arm["converged"] += 1
            if row["calls"] is not None:
                arm["calls"].append(row["calls"])
            if row["wall_s"] is not None:
                arm["wall"].append(row["wall_s"])
    out = {}
    for arm, data in per_arm.items():
        out[arm] = {
            "cells": data["cells"],
            "finished": data["ok"],
            "converged": data["converged"],
            "median_calls": (
                statistics.median(data["calls"]) if data["calls"] else None
            ),
            "median_wall_s": (
                round(statistics.median(data["wall"]), 2) if data["wall"] else None
            ),
            "counted_over": len(data["calls"]),
        }
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--out-csv", type=Path, required=True)
    ap.add_argument("--out-json", type=Path, required=True)
    args = ap.parse_args(argv)

    rows = load(args.root)
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_csv.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    summary = summarize(rows)
    args.out_json.write_text(json.dumps(summary, indent=2) + "\n")
    for arm, data in sorted(summary.items()):
        print(
            f"{arm}: {data['converged']}/{data['cells']} converged, "
            f"median calls {data['median_calls']} over {data['counted_over']}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
