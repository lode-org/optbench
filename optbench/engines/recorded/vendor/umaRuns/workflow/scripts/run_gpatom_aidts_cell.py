#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "ase>=3.23",
#   "readcon-chemfiles",
#   "numpy",
#   "scipy",
#   "torch",
#   "fairchem-core",
#   "ase-gpatom @ git+https://gitlab.com/gpatom/ase-gpatom.git@572bd64ef61ccf498e061162609bb5f16e39d8a4",
# ]
#
# [[tool.uv.index]]
# name = "pytorch-cpu"
# url = "https://download.pytorch.org/whl/cpu"
# explicit = true
#
# [tool.uv.sources]
# torch = { index = "pytorch-cpu" }
# ///
# SPDX-License-Identifier: MIT
"""One single-ended GP saddle search with ase-gpatom AIDTS on FAIRChem UMA.

AIDTS is a dimer on a GP surrogate (Garijo del Rio / Garrido Torres).
The start is the reactant. The direction is the product, so the search
does not start from a reference saddle. vector_length stays at the
library default unless --vector-length is set.
"""
from __future__ import annotations

import argparse
import json
import os
import signal
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from public_gp_runtime import (  # noqa: E402
    apply_run_accounting,
    alias_legacy_ase,
    atomic_fmax,
    bind_charge_spin,
    oracle_calls,
    package_version,
    read_con,
    slurm_record,
    uma_oracle,
)


def import_aidts():
    alias_legacy_ase()
    from public_gp_runtime import (
        alias_gpatom_database,
        patch_aidmodel_signature,
        patch_gpatom_calculate,
    )

    alias_gpatom_database()
    patch_gpatom_calculate()
    patch_aidmodel_signature()
    from gpatom.aidts import AIDTS

    return AIDTS


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--label", required=True)
    p.add_argument("--reactant", type=Path)
    p.add_argument("--product", type=Path)
    p.add_argument("--model", default="uma-s-1p1")
    p.add_argument("--task-name", default="omol")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--spin", type=int, default=1)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--fmax", type=float, default=0.0514221)
    p.add_argument("--wall-s", type=int, default=2700)
    p.add_argument("--steps", type=int, default=200)
    p.add_argument("--vector-length", type=float, default=0.7)
    p.add_argument("--work-dir", type=Path, default=None)
    p.add_argument("--panel", default="baker")
    p.add_argument("--record-error", default=None)
    p.add_argument("--preflight", action="store_true")
    return p.parse_args()


def main() -> int:
    args = parse_args()
    rec = {
        "label": args.label,
        "engine": "ase_gpatom_aidts",
        "backend": "fairchem",
        "api": "gpatom.aidts.AIDTS",
        "panel": args.panel,
        "band": "single-ended-dimer",
        "neb_family": "dimer",
        "oci_neb": False,
        "model": args.model,
        "task_name": args.task_name,
        "charge": args.charge,
        "spin": args.spin,
        "fmax": args.fmax,
        "steps": args.steps,
        "vector_length": args.vector_length,
        "start": "reactant",
        "direction": "product",
        "wall_s": args.wall_s,
        "ok": False,
        "calls": None,
        "calls_before_run": None,
        "calls_during_run": None,
        "calls_validation": None,
        "engine_function_calls": None,
        "wall_used_s": None,
        "error": None,
        "converged": None,
        "slurm": slurm_record(),
        "source": {
            "url": "https://gitlab.com/gpatom/ase-gpatom",
            "commit": "572bd64ef61ccf498e061162609bb5f16e39d8a4",
            "module": "gpatom/aidts.py",
        },
    }

    def write() -> None:
        apply_run_accounting(rec)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(rec, indent=2) + "\n")

    if args.record_error is not None:
        rec["error"] = args.record_error
        write()
        return 1

    if args.preflight:
        aidts = import_aidts()
        rec["api"] = f"{aidts.__module__}.{aidts.__name__}"
        print("preflight ok", rec["api"], package_version("ase-gpatom"), flush=True)
        return 0

    if args.reactant is None or args.product is None:
        rec["error"] = "reactant and product are required"
        write()
        return 1

    work = args.work_dir or (args.out.parent / f"{args.label}_work")
    work.mkdir(parents=True, exist_ok=True)
    rec["work_dir"] = str(work)
    os.chdir(work)
    calc = None
    search = None

    def on_alarm(_s, _f) -> None:
        rec["error"] = f"timeout {args.wall_s}s"
        rec["wall_used_s"] = args.wall_s
        rec["calls"] = oracle_calls(calc) if calc is not None else None
        write()
        raise SystemExit(2)

    signal.signal(signal.SIGALRM, on_alarm)
    signal.alarm(args.wall_s)
    t0 = time.perf_counter()
    try:
        AIDTS = import_aidts()
        rec["api"] = f"{AIDTS.__module__}.{AIDTS.__name__}"
        rec["ase_gpatom_version"] = package_version("ase-gpatom")
        rec["ase_version"] = package_version("ase")
        rec["fairchem_version"] = package_version("fairchem-core")
        start = read_con(args.reactant)
        end = read_con(args.product)
        for atoms in (start, end):
            bind_charge_spin(atoms, args.charge, args.spin)
        calc = uma_oracle(str(args.model), args.task_name, charge=args.charge, spin=args.spin)
        rec["oracle"] = calc.oracle_provenance
        rec["backend"] = calc.oracle_provenance["backend"]
        start.calc = calc
        before_init = oracle_calls(calc)
        search = AIDTS(
            atoms=start,
            atoms_vector=end,
            vector_length=args.vector_length,
            force_consistent=False,
            use_previous_observations=False,
        )
        after_init = oracle_calls(calc)
        rec["calls_before_run"] = (
            None if after_init is None or before_init is None else after_init - before_init
        )
        search.run(fmax=args.fmax, steps=args.steps, logfile=True)
        after_run = oracle_calls(calc)
        rec["calls_during_run"] = (
            None if after_run is None or after_init is None else after_run - after_init
        )
        calls = getattr(search, "function_calls", None)
        if isinstance(calls, int):
            rec["engine_function_calls"] = calls
        taken = getattr(search, "step", None)
        if isinstance(taken, int):
            rec["aidts_step"] = taken
        probe = search.atoms.copy()
        probe.calc = calc
        before_val = oracle_calls(calc) or 0
        energy = float(probe.get_potential_energy())
        fmax = atomic_fmax(probe)
        after_val = oracle_calls(calc) or 0
        rec["validation"] = {
            "energy_ev": energy,
            "fmax": fmax,
            "meets_fmax": bool(fmax <= args.fmax),
            "calls": after_val - before_val,
            "fmax_target": args.fmax,
        }
        rec["calls_validation"] = rec["validation"]["calls"]
        rec["calls"] = oracle_calls(calc)
        rec["converged"] = rec["validation"]["meets_fmax"]
        rec["ok"] = rec["converged"]
        rec["wall_used_s"] = time.perf_counter() - t0
    except SystemExit:
        raise
    except Exception as exc:
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["traceback"] = traceback.format_exc()
        rec["wall_used_s"] = time.perf_counter() - t0
        rec["calls"] = oracle_calls(calc) if calc is not None else None
        if search is not None:
            calls = getattr(search, "function_calls", None)
            if isinstance(calls, int):
                rec["engine_function_calls"] = calls
            taken = getattr(search, "step", None)
            if isinstance(taken, int):
                rec["aidts_step"] = taken
        write()
        return 1
    finally:
        signal.alarm(0)
    write()
    return 0 if rec["ok"] else 3


if __name__ == "__main__":
    raise SystemExit(main())
