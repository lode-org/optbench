# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
#!/usr/bin/env python3
"""Join the endpoint-set by method matrix, keeping the cells that failed.

The rows a benchmark drops are usually the ones that separate the
methods. Averaging only over cells every arm completed makes a method
that cannot finish a cell look identical to one that finishes it
expensively, and the reader cannot tell which happened.

So every arm reports three counts and not one: how many cells it
finished, how many it finished with a barrier that is actually a barrier,
and how many it did not finish at all with the reason. Call averages
state the number of cells they cover, and a cell missing from one arm is
excluded from the paired comparison for every arm rather than silently
shrinking one column.
"""

from __future__ import annotations

import argparse
import csv
import json
import statistics as st
import sys
from pathlib import Path

FIELDS = [
    "endpoint_set", "arm", "label", "ok", "reason",
    "converged", "calls", "string_calls", "refine_calls",
    "forward_barrier_eV", "reverse_barrier_eV", "positive_barrier",
]


def load(root: Path) -> list[dict]:
    rows = []
    for res in sorted(root.glob("*/*/*/result.json")):
        try:
            d = json.loads(res.read_text())
        except (OSError, json.JSONDecodeError) as exc:
            eset, arm, label = res.parts[-4], res.parts[-3], res.parts[-2]
            rows.append({"endpoint_set": eset, "arm": arm, "label": label,
                         "ok": False, "reason": f"unreadable result: {exc}"})
            continue
        fwd, rev = d.get("forward_barrier_eV"), d.get("reverse_barrier_eV")
        d["positive_barrier"] = (
            fwd is not None and rev is not None and fwd > 0 and rev > 0
        )
        rows.append(d)
    return rows


def summarize(rows: list[dict]) -> dict:
    sets = sorted({r["endpoint_set"] for r in rows})
    arms = sorted({r["arm"] for r in rows})
    out = {"endpoint_sets": sets, "arms": arms, "cells": {}}

    for eset in sets:
        block = {}
        # A cell only enters the paired average if every arm finished it,
        # so the columns describe the same systems.
        common = None
        for arm in arms:
            done = {r["label"] for r in rows
                    if r["endpoint_set"] == eset and r["arm"] == arm and r.get("ok")}
            common = done if common is None else (common & done)
        common = common or set()

        for arm in arms:
            sel = [r for r in rows if r["endpoint_set"] == eset and r["arm"] == arm]
            ok = [r for r in sel if r.get("ok")]
            dnf = [r for r in sel if not r.get("ok")]
            pos = [r for r in ok if r.get("positive_barrier")]
            paired = [r for r in ok if r["label"] in common]
            calls = [r["calls"] for r in paired if r.get("calls") is not None]
            block[arm] = {
                "cells": len(sel),
                "finished": len(ok),
                "positive_barrier": len(pos),
                "did_not_finish": len(dnf),
                "dnf_labels": sorted(r["label"] for r in dnf),
                "dnf_reasons": sorted({str(r.get("reason", "")) for r in dnf}),
                "paired_cells": len(paired),
                "calls_mean_over_paired": round(st.mean(calls), 1) if calls else None,
                "calls_median_over_paired": round(st.median(calls), 1) if calls else None,
            }
        block["_paired_labels"] = sorted(common)
        out["cells"][eset] = block

    # The comparison this table exists for: a cell one arm cannot finish
    # and another can.
    split = []
    for eset in sets:
        for label in sorted({r["label"] for r in rows if r["endpoint_set"] == eset}):
            status = {}
            for arm in arms:
                m = [r for r in rows
                     if r["endpoint_set"] == eset and r["arm"] == arm
                     and r["label"] == label]
                status[arm] = bool(m and m[0].get("ok"))
            if len(set(status.values())) > 1:
                split.append({"endpoint_set": eset, "label": label,
                              "finished": status})
    out["arms_disagree_on"] = split
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--out-csv", type=Path, required=True)
    ap.add_argument("--out-json", type=Path, required=True)
    args = ap.parse_args(argv)

    rows = load(args.root)
    if not rows:
        print("no matrix cells found", file=sys.stderr)
        return 1

    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    summary = summarize(rows)
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
