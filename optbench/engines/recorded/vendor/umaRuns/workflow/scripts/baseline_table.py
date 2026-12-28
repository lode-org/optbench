#!/usr/bin/env python3
"""Tidy per-cell table and per-method summary of the baseline campaign.

Reads <results>/<board>/matrix/<set>/<arm>/<label>/result.json (the layout of
the matrix rules) and writes one CSV row per cell and arm:

  board, set, arm, method, seed, label, calls, total_calls, wall_s,
  converged, at_cap, accepted, first_order, n_imaginary, fmax_eV_A,
  validation_calls, cores, threads

``calls`` is the search cost reported by the arm (oracle evaluations, every
one); ``total_calls`` adds the freezing string behind a Sella start.
``converged`` means the method stopped at the force tolerance by its own
test; ``accepted`` means it also passed the Hessian validation of
validate_baseline_saddle.py (maximum atomic force below the tolerance and
exactly one resolved negative mode), the test the native boards apply.
A run stopped by a cap is converged=false, at_cap=true, with the calls it
spent. ``cores`` is the arm's resource request (ranks x cpus per rank).

The summary groups the FSM replicates by seed and reports the median over the
replicates of each cell's calls, then the median over cells, with the spread
(min and max of the per-seed medians).
"""
from __future__ import annotations

import argparse
import csv
import json
import statistics as st
import sys
from pathlib import Path


def method_of(arm: str) -> tuple[str, str]:
    """(method, seed) from an arm name such as fsm_ric_s2."""
    if arm.startswith("fsm_ric_s"):
        return "fsm_ric", arm.rsplit("_s", 1)[1]
    return arm, ""


def rows_for(results: Path, arms_cfg: dict) -> list[dict]:
    out = []
    for f in sorted(results.glob("*/matrix/*/*/*/result.json")):
        label, arm, es, _, board = f.parts[-2], f.parts[-3], f.parts[-4], None, f.parts[-6]
        rec = json.loads(f.read_text())
        method, seed = method_of(arm)
        cfg = arms_cfg.get(arm, {})
        calls = rec.get("calls")
        seed_calls = rec.get("seed_calls") or 0
        converged = bool(rec.get("ok") and rec.get("converged", True))
        out.append({
            "board": board, "set": es, "arm": arm, "method": method, "seed": seed,
            "label": label, "calls": calls,
            "total_calls": (calls + seed_calls) if calls is not None else None,
            "wall_s": rec.get("wall_s"), "converged": converged,
            "at_cap": bool(rec.get("stopped_at_cap")),
            "accepted": rec.get("val_accepted"), "first_order": rec.get("val_first_order"),
            "n_imaginary": rec.get("val_n_imaginary"), "fmax_eV_A": rec.get("val_fmax_eV_A", rec.get("fmax_atom_eV_A")),
            "validation_calls": rec.get("validation_calls"),
            "cores": int(cfg.get("ranks", 1)) * int(cfg.get("cpus_per_task", 1)),
            "threads": cfg.get("linalg_threads"),
        })
    return out


def summarise(rows: list[dict]) -> list[dict]:
    groups: dict[tuple, list[dict]] = {}
    for r in rows:
        groups.setdefault((r["board"], r["set"], r["method"]), []).append(r)
    out = []
    for (board, es, method), g in sorted(groups.items()):
        labels = sorted({r["label"] for r in g})
        seeds = sorted({r["seed"] for r in g})
        per_seed = []
        for s in seeds:
            cs = [r["total_calls"] for r in g if r["seed"] == s and r["converged"] and r["total_calls"] is not None]
            per_seed.append(st.median(cs) if cs else None)
        valid = [x for x in per_seed if x is not None]
        walls = [r["wall_s"] for r in g if r["converged"] and r["wall_s"] is not None]
        out.append({
            "board": board, "set": es, "method": method, "cells": len(labels), "seeds": len(seeds),
            "runs": len(g), "converged": sum(r["converged"] for r in g),
            "accepted": sum(bool(r["accepted"]) for r in g),
            "at_cap": sum(r["at_cap"] for r in g),
            "median_calls": st.median(valid) if valid else None,
            "min_seed_median": min(valid) if valid else None, "max_seed_median": max(valid) if valid else None,
            "median_wall_s": st.median(walls) if walls else None,
            "cores": g[0]["cores"],
        })
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", type=Path, required=True, help="campaign results root")
    ap.add_argument("--config", type=Path, action="append", default=[], help="arm configs (yaml), for cores")
    ap.add_argument("--out-csv", type=Path, required=True)
    ap.add_argument("--out-summary", type=Path, required=True)
    args = ap.parse_args(argv)
    arms_cfg: dict = {}
    if args.config:
        import yaml

        for c in args.config:
            arms_cfg.update(yaml.safe_load(c.read_text())["endpoint_matrix"]["arms"])
    rows = rows_for(args.results, arms_cfg)
    if not rows:
        print("no result.json under %s" % args.results, file=sys.stderr)
        return 1
    with args.out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    summ = summarise(rows)
    with args.out_summary.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summ[0]))
        w.writeheader(); w.writerows(summ)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
