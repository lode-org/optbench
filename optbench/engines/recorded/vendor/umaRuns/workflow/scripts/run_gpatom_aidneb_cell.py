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
#   "aidts-gpmin @ git+https://gitlab.com/gpatom/aidts-gpmin.git@65a9a19836f058ca64932596fa5d9fd9b596e9fe",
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
"""Run one Baker cell with AIDNEB on the shared UMA oracle.

Public API: aidtsgpmin.aidneb.AIDNEB(calculator=...), GitLab commit
65a9a198. The library turns on climbing-image NEB only after the
surrogate uncertainty is under its own threshold. That is CI-NEB on
the surrogate, not OCI-NEB. ase.neb and ase.dimer were removed from
ASE; the adapter aliases them to ase.mep before import.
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
    bind_charge_spin,
    oracle_calls,
    package_version,
    read_con,
    slurm_record,
    uma_oracle,
    resolve_run_paths,
    seal_campaign_acceptance,
    validate_public_path,
)


def import_aidneb():
    alias_legacy_ase()
    from aidtsgpmin.aidneb import AIDNEB

    return AIDNEB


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
    p.add_argument("--validation-wall-s", type=float, default=540)
    p.add_argument("--n-images", type=int, default=8)
    p.add_argument("--wall-s", type=int, default=2700)
    p.add_argument("--ml-steps", type=int, default=250)
    p.add_argument("--work-dir", type=Path, default=None)
    p.add_argument("--panel", default="baker")
    p.add_argument("--record-error", default=None)
    p.add_argument(
        "--preflight",
        action="store_true",
        help="Import aidts-gpmin AIDNEB and exit.",
    )
    return p.parse_args()


def main() -> int:
    args = parse_args()
    resolve_run_paths(args)
    rec = {
        "label": args.label,
        "engine": "ase_gpatom",
        "backend": "fairchem",
        "api": "aidtsgpmin.aidneb.AIDNEB",
        "panel": args.panel,
        "band": "neb-then-conditional-ci-neb",
        "neb_family": "ci-neb",
        "oci_neb": False,
        "model": args.model,
        "task_name": args.task_name,
        "charge": args.charge,
        "spin": args.spin,
        "fmax": args.fmax,
        "n_images": args.n_images,
        "wall_s": args.wall_s,
        "validation_timeout_s": args.validation_wall_s,
        "ml_steps": args.ml_steps,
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
            "url": "https://gitlab.com/gpatom/aidts-gpmin",
            "commit": "65a9a19836f058ca64932596fa5d9fd9b596e9fe",
        },
    }

    def write() -> None:
        seal_campaign_acceptance(rec)
        apply_run_accounting(rec)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(rec, indent=2) + "\n")

    if args.record_error is not None:
        rec["error"] = args.record_error
        write()
        return 1

    sys.path.insert(0, str(Path(__file__).resolve().parent))

    if args.preflight:
        aidneb = import_aidneb()
        rec["api"] = f"{aidneb.__module__}.{aidneb.__name__}"
        print("preflight ok", rec["api"], flush=True)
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
    neb = None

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
        AIDNEB = import_aidneb()
        rec["api"] = f"{AIDNEB.__module__}.{AIDNEB.__name__}"
        rec["aidts_gpmin_version"] = package_version("aidts-gpmin")
        rec["ase_version"] = package_version("ase")
        rec["fairchem_version"] = package_version("fairchem-core")
        start = read_con(args.reactant)
        end = read_con(args.product)
        for atoms in (start, end):
            bind_charge_spin(atoms, args.charge, args.spin)
        calc = uma_oracle(str(args.model), args.task_name, charge=args.charge, spin=args.spin)
        rec["oracle"] = calc.oracle_provenance
        rec["backend"] = calc.oracle_provenance["backend"]
        neb = AIDNEB(
            start=start,
            end=end,
            interpolation="idpp",
            n_images=args.n_images,
            mic=False,
            calculator=calc,
            use_previous_observations=False,
            force_consistent=False,
        )
        before = oracle_calls(calc)
        rec["calls_before_run"] = before
        neb.run(fmax=args.fmax, ml_steps=args.ml_steps, dt=0.05)
        during = oracle_calls(calc)
        rec["calls_during_run"] = None if during is None or before is None else during - before
        calls = getattr(neb, "function_calls", None)
        if isinstance(calls, int):
            rec["engine_function_calls"] = calls
        images = list(getattr(neb, "images", []) or [])
        # The pinned run loop returns only at its force/uncertainty stop.
        rec["library_converged"] = True
        signal.alarm(0)
        validate_public_path(
            rec, images, calc, work,
            optimizer_stopped=rec["library_converged"],
            search_wall_s=time.perf_counter() - t0,
        )
        rec["wall_used_s"] = time.perf_counter() - t0
    except SystemExit:
        raise
    except Exception as exc:
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["traceback"] = traceback.format_exc()
        rec["wall_used_s"] = time.perf_counter() - t0
        if "total_oracle_calls" not in rec:
            rec["calls"] = oracle_calls(calc)
        if neb is not None:
            calls = getattr(neb, "function_calls", None)
            if isinstance(calls, int):
                rec["engine_function_calls"] = calls
        write()
        return 1
    finally:
        signal.alarm(0)
    write()
    return 0 if rec["ok"] else 3


if __name__ == "__main__":
    raise SystemExit(main())
