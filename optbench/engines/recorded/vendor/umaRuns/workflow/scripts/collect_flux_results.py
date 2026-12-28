# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
#!/usr/bin/env python3
"""Collect a flux campaign result tree into the figure CSV.

The Elja campaign writes one run.json per
<system>/<config>/np<ranks>/trial<n>/ with its own field names. The
figure stage reads one flat table. This is the adapter, kept separate
so neither side has to know the other's schema.

A cell directory with no run.json is a cell that did not finish, and
is emitted as such rather than skipped: the number of cells a campaign
attempted is part of its result.
"""

import argparse
import csv
import json
from pathlib import Path

FIELDS = [
    "arm",
    "label",
    "ok",
    "converged",
    "calls",
    "wall_s",
    "forward_barrier_eV",
    "reason",
]


def read_cell(cell_dir, arm, label):
    result = cell_dir / "run.json"
    row = {
        "arm": arm,
        "label": label,
        "ok": False,
        "converged": False,
        "calls": None,
        "wall_s": None,
        "forward_barrier_eV": None,
        "reason": "no run.json",
    }
    if not result.exists():
        log = cell_dir / "run.log"
        if log.exists():
            tail = log.read_text(errors="replace").strip().splitlines()
            row["reason"] = tail[-1][:200] if tail else "empty log"
        return row
    with result.open() as fh:
        record = json.load(fh)
    row["ok"] = record.get("rc") == 0
    row["converged"] = str(record.get("converged", "")).lower() == "yes"
    row["calls"] = record.get("evals")
    row["wall_s"] = record.get("wall_internal_s") or record.get(
        "wall_external_s"
    )
    row["forward_barrier_eV"] = record.get("barrier_eV") or record.get(
        "endpoint_eV"
    )
    row["reason"] = "" if row["ok"] else f"rc={record.get('rc')}"
    return row


def collect(root):
    rows = []
    for system_dir in sorted(p for p in root.iterdir() if p.is_dir()):
        label = system_dir.name
        for arm_dir in sorted(p for p in system_dir.iterdir() if p.is_dir()):
            for trial_dir in sorted(arm_dir.glob("np*/trial*")):
                rows.append(read_cell(trial_dir, arm_dir.name, label))
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--out-csv", type=Path, required=True)
    args = ap.parse_args(argv)

    rows = collect(args.root)
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_csv.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    arms = {}
    for row in rows:
        stats = arms.setdefault(row["arm"], [0, 0])
        stats[0] += 1
        if row["converged"]:
            stats[1] += 1
    for arm, (cells, converged) in sorted(arms.items()):
        print(f"{arm}: {converged}/{cells} converged", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
