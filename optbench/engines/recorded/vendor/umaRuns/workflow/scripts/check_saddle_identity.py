# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
"""Check converged energies against the benchmark reference upper bound.

A lower saddle energy satisfies the reference criterion. The permitted
positive excess is set by --tolerance. Force convergence and Hessian index
are checked by the native saddle validator.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import sys

from native_acceptance import energy_is_acceptable


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=pathlib.Path, required=True)
    ap.add_argument("--reference", type=pathlib.Path, required=True,
                    help="label -> reference TS energy on this potential")
    ap.add_argument("--tolerance", type=float, default=0.05,
                    help="maximum permitted energy excess above the reference, in eV")
    ap.add_argument("--out", type=pathlib.Path)
    a = ap.parse_args()

    ref = json.loads(a.reference.read_text())
    # Either a flat {label: saddle energy} map or the reference_energies.py
    # document {"systems": {label: {"ts": ..., "barrier": ...}}}.
    systems = ref.get("systems", ref)
    rows, wrong = [], 0
    for path in sorted(a.root.glob("*/result.json")):
        label = path.parent.name
        rec = json.loads(path.read_text())
        if not rec.get("ok"):
            continue
        entry = systems.get(label)
        if isinstance(entry, dict):
            # A single-ended cell reports the saddle energy; a band cell
            # reports the forward barrier. Compare like with like.
            if rec.get("saddle_energy_eV") is not None:
                got, want = rec["saddle_energy_eV"], entry.get("ts")
            else:
                got, want = rec.get("forward_barrier_eV"), entry.get("barrier")
        else:
            got = rec.get("saddle_energy_eV", rec.get("saddle_energy"))
            want = entry
        if got is None or want is None:
            continue
        delta = got - want
        same = energy_is_acceptable(delta, a.tolerance)
        wrong += 0 if same else 1
        rows.append({"label": label, "converged_eV": got,
                     "reference_eV": want, "delta_eV": round(delta, 3),
                     "energy_accepted": same})
        print("%-16s %10.3f %10.3f %+8.3f %s"
              % (label, got, want, delta, "" if same else "ABOVE BOUND"))

    print("checked=%d above_bound=%d tolerance=%.3f eV"
          % (len(rows), wrong, a.tolerance))
    if a.out:
        a.out.write_text(json.dumps(
            {"tolerance_eV": a.tolerance, "checked": len(rows),
             "above_bound": wrong, "cells": rows}, indent=2) + "\n")
    return 1 if wrong else 0


if __name__ == "__main__":
    raise SystemExit(main())
