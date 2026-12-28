#!/usr/bin/env python3
"""Lift finished native boards into the tracked provenance tree and the
manuscript's summary documents.

A board's cells live under results/<board>/<set>/<label>/result.json. The
collector copies each record into umaRuns/provenance/<campaign> with a
digest per file and the aggregate; the summary writes the per-cell
document the manuscript's table generator consumes. Both refuse a board
that is not complete: a table built from a subset wears the whole
campaign's label.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import subprocess
import sys

REPRO = pathlib.Path(__file__).resolve().parents[1]
UMA = REPRO / "umaRuns"
CAMPAIGNS = {
    "birkholz": ("birkholz", "birkholz_gp_dimer", 20),
    "irc": ("baker", "baker24_irc_gp_oie", 24),
    "plain": ("baker", "baker24_plain_gp_oie", 24),
}


def complete(cells_root: pathlib.Path, expected: int) -> list[str]:
    missing = []
    for result in sorted(cells_root.glob("*/result.json")):
        record = json.loads(result.read_text())
        if record.get("status") != "finished":
            missing.append(result.parent.name)
    recorded = len(list(cells_root.glob("*/result.json")))
    if recorded != expected:
        missing.append(f"{recorded} of {expected} cells recorded")
    return missing


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    for key in CAMPAIGNS:
        ap.add_argument(f"--{key}", type=pathlib.Path, help=f"{key} board directory")
    ap.add_argument("--paper-data", type=pathlib.Path,
                    help="manuscript src/figures/data directory for the summary documents")
    ap.add_argument("--provenance", type=pathlib.Path, default=UMA / "provenance")
    a = ap.parse_args()
    rc = 0
    for key, (subset, campaign, expected) in CAMPAIGNS.items():
        board = getattr(a, key)
        if board is None:
            continue
        cells = board / subset
        missing = complete(cells, expected)
        if missing:
            print(f"{campaign}: incomplete board {board}: {', '.join(missing)}", file=sys.stderr)
            rc = 1
            continue
        subprocess.run([sys.executable, str(UMA / "workflow/scripts/collect_provenance.py"),
                        "--root", str(cells), "--campaign", campaign,
                        "--out", str(a.provenance), "--calls-key", "total_calls"], check=True)
        if a.paper_data is not None:
            out = a.paper_data / f"{campaign}_summary.json"
            subprocess.run([sys.executable, str(UMA / "workflow/scripts/campaign_summary.py"),
                            "--root", str(cells), "--name", campaign,
                            "--expected", str(expected), "--out", str(out)], check=True)
            print(f"{campaign}: summary written to {out}")
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
