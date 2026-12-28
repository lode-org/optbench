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
#   "cffi>=1.0.0",
#   "mpi4py>=3.0.3",
#   "pyxtal>=1.0.5",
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
"""Run one Baker cell with MaterSim GPR_calculator on the FAIRChem UMA wrapper.

Results are JSON under umaRuns/results/baselines/gpr_calculator/.
Do not invent a number if the run dies.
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
    alias_ase_for_gpr,
    alias_scipy_for_gpr,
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


def public_root(path: Path) -> str:
    text = str(path.resolve())
    for marker in ("/Git/Github/", "/Git/Gitlab/"):
        if marker in text:
            return text.split(marker, 1)[1]
    return path.name


def git_rev(root: Path) -> str | None:
    head = root / ".git" / "HEAD"
    if not head.is_file():
        return None
    ref = head.read_text().strip()
    if ref.startswith("ref:"):
        ref_path = root / ".git" / ref.split(":", 1)[1].strip()
        if ref_path.is_file():
            return ref_path.read_text().strip()
        return None
    return ref


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--label", required=True)
    p.add_argument("--reactant", type=Path)
    p.add_argument("--product", type=Path)
    p.add_argument("--model", default="uma-s-1p1")
    p.add_argument("--task-name", default="omol")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--spin", type=int, default=1)
    p.add_argument("--gpr-root", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--fmax", type=float, default=0.0514221)
    p.add_argument("--validation-wall-s", type=float, default=540)
    p.add_argument("--n-images", type=int, default=8)
    p.add_argument("--wall-s", type=int, default=2051)
    p.add_argument("--steps", type=int, default=400)
    p.add_argument("--algo", default="BFGS")
    p.add_argument("--noise-e", type=float, default=0.002)
    p.add_argument("--noise-f", type=float, default=0.1)
    p.add_argument("--kernel", default="RBF")
    p.add_argument("--panel", default="baker")
    p.add_argument("--work-dir", type=Path, default=None)
    p.add_argument("--record-error", default=None)
    p.add_argument(
        "--preflight",
        action="store_true",
        help="Import gpr_calc (compiles cffi kernels) and exit.",
    )
    return p.parse_args()


def main() -> int:
    args = parse_args()
    resolve_run_paths(args)
    rec = {
        "label": args.label,
        "engine": "matersim_gpr_calculator",
        "backend": "fairchem",
        "panel": args.panel,
        "band": "neb",
        "neb_family": "neb",
        "oci_neb": False,
        "model": args.model,
        "task_name": args.task_name,
        "charge": args.charge,
        "spin": args.spin,
        "gpr_root": public_root(args.gpr_root),
        "gpr_rev": git_rev(args.gpr_root),
        "fmax": args.fmax,
        "n_images": args.n_images,
        "algo": args.algo,
        "kernel": args.kernel,
        "noise_e": args.noise_e,
        "noise_f": args.noise_f,
        "wall_s": args.wall_s,
        "validation_timeout_s": args.validation_wall_s,
        "steps": args.steps,
        "ok": False,
        "calls": None,
        "calls_before_run": None,
        "calls_during_run": None,
        "calls_validation": None,
        "use_base": None,
        "use_surrogate": None,
        "fits": None,
        "nsteps": None,
        "wall_used_s": None,
        "error": None,
        "converged": None,
        "library_converged": None,
        "slurm": slurm_record(),
        "source": {
            "url": "https://github.com/MaterSim/GPR_calculator",
            "commit": "c4d63271a6e87a14171ed43fe85a56b38ee1bea1",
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
    sys.path.insert(0, str(args.gpr_root.resolve()))

    if args.preflight:
        alias_ase_for_gpr()
        alias_scipy_for_gpr()
        from gpr_calc.calculator import GPR
        from gpr_calc.gaussianprocess import GP
        from gpr_calc.NEB import neb_calc

        print("preflight ok", GP.__name__, GPR.__name__, neb_calc.__name__, flush=True)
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
    gp = None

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
        alias_ase_for_gpr()
        alias_scipy_for_gpr()
        from ase.mep import NEB
        from gpr_calc.calculator import GPR
        from gpr_calc.gaussianprocess import GP
        from gpr_calc.NEB import neb_calc

        rec["ase_version"] = package_version("ase")
        rec["fairchem_version"] = package_version("fairchem-core")
        start = read_con(args.reactant)
        end = read_con(args.product)
        for atoms in (start, end):
            bind_charge_spin(atoms, args.charge, args.spin)
        images = [start] + [start.copy() for _ in range(args.n_images - 2)] + [end]
        for atoms in images:
            bind_charge_spin(atoms, args.charge, args.spin)
        neb = NEB(images, k=0.1, climb=False, parallel=False, method="improvedtangent", remove_rotation_and_translation=False, world=None, allow_shared_calculator=False, precon=None)
        neb.interpolate(method="idpp", mic=False, apply_constraint=None)

        calc = uma_oracle(str(args.model), args.task_name, charge=args.charge, spin=args.spin)
        rec["oracle"] = calc.oracle_provenance
        rec["backend"] = calc.oracle_provenance["backend"]
        gp = GP.set_GPR(
            images,
            calc,
            kernel=args.kernel,
            noise_e=args.noise_e,
            noise_f=args.noise_f,
        )
        before = oracle_calls(calc)
        rec["calls_before_run"] = before
        gpr = GPR(base=calc, ff=gp, save=False)
        # NEB.py takes the hybrid branch only when calculator.name == "gpr".
        # The class leaves that attribute unset (the assignment is commented out).
        if getattr(gpr, "name", None) != "gpr":
            gpr.name = "gpr"
            rec["gpr_name_set"] = True
        neb_out = neb_calc(
            images,
            gpr,
            algo=args.algo,
            fmax=args.fmax,
            steps=args.steps,
        )
        during = oracle_calls(calc)
        rec["calls_during_run"] = None if during is None or before is None else during - before
        rec["library_converged"] = bool(getattr(neb_out, "converged", False))
        rec["nsteps"] = int(getattr(neb_out, "nsteps", -1))
        signal.alarm(0)
        validate_public_path(
            rec, images, calc, work,
            optimizer_stopped=rec["library_converged"],
            search_wall_s=time.perf_counter() - t0,
        )
        rec["use_base"] = int(getattr(gp, "use_base", -1))
        rec["use_surrogate"] = int(getattr(gp, "use_surrogate", -1))
        rec["fits"] = int(getattr(gp, "fits", -1))
        rec["wall_used_s"] = time.perf_counter() - t0
    except SystemExit:
        raise
    except Exception as exc:
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["traceback"] = traceback.format_exc()
        rec["wall_used_s"] = time.perf_counter() - t0
        if calc is not None and "total_oracle_calls" not in rec:
            rec["calls"] = oracle_calls(calc)
        if gp is not None:
            rec["use_base"] = int(getattr(gp, "use_base", -1))
            rec["use_surrogate"] = int(getattr(gp, "use_surrogate", -1))
            rec["fits"] = int(getattr(gp, "fits", -1))
        write()
        return 1
    finally:
        signal.alarm(0)
    write()
    return 0 if rec["ok"] else 3


if __name__ == "__main__":
    raise SystemExit(main())
