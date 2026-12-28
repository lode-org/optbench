#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""One UMA energy on a reactant. Records the call. Not a search."""
from __future__ import annotations

import json
import sys
import time
import traceback
from pathlib import Path

from public_gp_runtime import bind_charge_spin, oracle_calls, read_con, uma_oracle


def main() -> int:
    reactant = Path(sys.argv[1])
    out = Path(sys.argv[2])
    charge = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    spin = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    rec = {
        "engine": "fairchem_uma_probe",
        "model": "uma-s-1p1",
        "task_name": "omol",
        "ok": False,
        "calls": None,
        "error": None,
    }
    t0 = time.perf_counter()
    try:
        atoms = read_con(reactant)
        bind_charge_spin(atoms, charge, spin)
        calc = uma_oracle("uma-s-1p1", "omol")
        atoms.calc = calc
        rec["energy_ev"] = float(atoms.get_potential_energy())
        rec["calls"] = oracle_calls(calc)
        rec["ok"] = rec["calls"] == 1
        rec["wall_used_s"] = time.perf_counter() - t0
    except Exception as exc:
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["traceback"] = traceback.format_exc()
        rec["wall_used_s"] = time.perf_counter() - t0
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rec, indent=2) + "\n")
    print(out.read_text())
    return 0 if rec["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
