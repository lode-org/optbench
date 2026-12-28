# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
"""Aggregate a lever matrix: one row per (endpoint set, arm) with the
converged count, oracle-call statistics over converged cells, and wall
statistics, from results/<campaign>/matrix/<eset>/<arm>/<label>/result.json.

    uv run --script levers_table.py --root results/baker24_uma/matrix --out provenance/baker24_levers.json
    uv run --script levers_table.py --set birkholz --cells gp_dimer=results/birkholz_uma_fr/dimer \
        --cells fsm_ric=results/birkholz_uma_fr/matrix/plain/fsm_ric --out provenance/birkholz_levers.json
"""
from __future__ import annotations

import argparse
import json
import statistics
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from campaign_summary import normalize  # noqa: E402


def summarize(cells: list[dict]) -> dict:
    conv = [c for c in cells if c.get("ok") and c.get("converged")]
    calls = [c.get("total_calls") or c.get("calls") for c in conv]
    calls = [int(x) for x in calls if x is not None]
    wall = [float(c["wall_s"]) for c in conv if c.get("wall_s") is not None]
    out = {"cells": len(cells), "converged": len(conv)}
    if calls:
        out.update(calls_mean=round(statistics.mean(calls), 1), calls_median=statistics.median(calls),
                   calls_min=min(calls), calls_max=max(calls))
    if wall:
        out.update(wall_mean_s=round(statistics.mean(wall), 1), wall_median_s=round(statistics.median(wall), 1),
                   wall_max_s=round(max(wall), 1))
    out["failed"] = sorted(c["label"] for c in cells if not (c.get("ok") and c.get("converged")))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, help="results/<campaign>/matrix")
    ap.add_argument("--cells", action="append", default=[], metavar="ARM=DIR",
                    help="explicit arm cell directory (DIR/<label>/result.json); "
                    "grouped under the endpoint set given by --set")
    ap.add_argument("--set", default="plain", help="endpoint-set name for --cells rows")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    table: dict[str, dict] = {}
    found = [(r.parent.parent.parent.name, r.parent.parent.name, r)
             for r in sorted(args.root.glob("*/*/*/result.json"))] if args.root else []
    for spec in args.cells:
        arm, _, cell_dir = spec.partition("=")
        found += [(args.set, arm, r) for r in sorted(Path(cell_dir).glob("*/result.json"))]
    for eset, arm, result in found:
        label = result.parent.name
        try:
            d = normalize(json.loads(result.read_text()))
        except json.JSONDecodeError:
            d = {"ok": False, "reason": "unreadable result.json"}
        d["label"] = label
        table.setdefault(eset, {}).setdefault(arm, []).append(d)
    doc = {eset: {arm: summarize(cells) for arm, cells in arms.items()} for eset, arms in table.items()}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(doc, indent=1))
    for eset, arms in doc.items():
        for arm, s in arms.items():
            print(f"{eset:6s} {arm:18s} {s['converged']:2d}/{s['cells']:2d} calls {s.get('calls_mean','-'):>6} med {s.get('calls_median','-'):>5} "
                  f"[{s.get('calls_min','-')}, {s.get('calls_max','-')}] wall med {s.get('wall_median_s','-')} max {s.get('wall_max_s','-')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
