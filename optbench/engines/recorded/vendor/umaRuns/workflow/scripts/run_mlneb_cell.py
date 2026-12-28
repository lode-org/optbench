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
"""Run one cell with CatLearn ML-NEB on FAIRChem UMA.

Public API, pinned by the launcher, is catlearn.optimize.mlneb.MLNEB
(SUNCAT CatLearn, Garrido Torres et al.). A checkout that still has
catlearn.activelearning.mlneb is the DTU/Andreas layout and is used
when that module is the one on the path. The public max_step argument
is an uncertainty stop, not an ASE FIRE step, so --maxstep is recorded
and applied only when the constructor accepts local_opt_kwargs.
"""
from __future__ import annotations

import argparse
import inspect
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
    prepare_catlearn_endpoints,
    ensure_catlearn_scalar_indices,
    patch_catlearn_mask,
    patch_catlearn_neb,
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


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--label", required=True)
    p.add_argument("--reactant", type=Path)
    p.add_argument("--product", type=Path)
    p.add_argument("--model", default="uma-s-1p1")
    p.add_argument("--task-name", default="omol")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--spin", type=int, default=1)
    p.add_argument("--engine", type=Path, default=None)
    p.add_argument("--schema", type=Path, default=None)
    p.add_argument("--catlearn-root", type=Path, default=None)
    p.add_argument("--calc-dir", type=Path, default=None)
    p.add_argument(
        "--backend",
        choices=("fairchem", "rgpot"),
        default="fairchem",
        help="fairchem is the ASE wrapper the FSM board uses; rgpot is the C ABI.",
    )
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--fmax", type=float, default=0.0514221)
    p.add_argument("--validation-wall-s", type=float, default=540)
    p.add_argument("--n-images", type=int, default=8)
    p.add_argument("--wall-s", type=int, default=2700)
    p.add_argument("--ml-steps", type=int, default=250)
    p.add_argument("--steps", type=int, default=50)
    p.add_argument(
        "--maxstep",
        type=float,
        default=0.05,
        help="ASE FIRE maxstep, passed only to a constructor that accepts local_opt_kwargs.",
    )
    p.add_argument("--work-dir", type=Path, default=None)
    p.add_argument("--record-error", default=None)
    p.add_argument("--preflight", action="store_true")
    p.add_argument("--panel", default="baker")
    p.add_argument("--band", default="ci-neb-on-surrogate")
    return p.parse_args()


def load_mlneb(root: Path | None):
    if root is not None:
        sys.path.insert(0, str(root.resolve()))
    alias_legacy_ase()
    try:
        from catlearn.activelearning.mlneb import MLNEB

        return MLNEB, "catlearn.activelearning.mlneb.MLNEB"
    except ImportError:
        from catlearn.optimize.mlneb import MLNEB

        return MLNEB, "catlearn.optimize.mlneb.MLNEB"


def construct(MLNEB, start, end, calc, args):
    params = inspect.signature(MLNEB.__init__).parameters
    kw = {}
    if "ase_calc" in params:
        kw["ase_calc"] = calc
    elif "calculator" in params:
        kw["calculator"] = calc
    if "n_images" in params:
        kw["n_images"] = args.n_images
    maxstep_applied = False
    if "neb_interpolation" in params:
        kw["neb_interpolation"] = "idpp"
    elif "interpolation" in params:
        kw["interpolation"] = "idpp"
    if "restart" in params:
        kw["restart"] = False
    if "force_consistent" in params:
        kw["force_consistent"] = False
    if "verbose" in params:
        kw["verbose"] = True
    if "seed" in params:
        kw["seed"] = 1
    if "local_opt_kwargs" in params:
        kw["local_opt_kwargs"] = {
            "logfile": None,
            "maxstep": args.maxstep,
            "dt": min(0.05, args.maxstep),
        }
        maxstep_applied = True
    prepare_catlearn_endpoints(start, end, calc)
    return MLNEB(start=start, end=end, **kw), maxstep_applied


def run_neb(neb, args) -> None:
    params = inspect.signature(neb.run).parameters
    kw = {}
    if "fmax" in params:
        kw["fmax"] = args.fmax
    if "steps" in params:
        kw["steps"] = args.steps
    if "ml_steps" in params:
        kw["ml_steps"] = args.ml_steps
    neb.run(**kw)


def library_converged(neb, fmax: float):
    method = getattr(neb, "converged", None)
    if callable(method):
        try:
            return bool(method())
        except Exception:
            return None
    forces = getattr(neb, "max_abs_forces", None)
    unc = getattr(neb, "uncertainty_path", None)
    if forces is None or unc is None:
        return None
    import numpy as np

    try:
        max_unc = float(np.max(np.asarray(unc)[1:-1]))
    except Exception:
        return None
    # Public MLNEB stops when the force is at most fmax and the path
    # uncertainty is strictly below the default 0.05 eV.
    return bool(float(forces) <= fmax and max_unc < 0.05)


def main() -> int:
    args = parse_args()
    resolve_run_paths(args)
    rec = {
        "label": args.label,
        "engine": "dtu_catlearn_mlneb",
        "backend": args.backend,
        "panel": args.panel,
        "band": args.band,
        "neb_family": "ci-neb",
        "oci_neb": False,
        "model": args.model,
        "task_name": args.task_name,
        "charge": args.charge,
        "spin": args.spin,
        "fmax": args.fmax,
        "n_images": args.n_images,
        "maxstep": args.maxstep,
        "maxstep_applied": None,
        "wall_s": args.wall_s,
        "validation_timeout_s": args.validation_wall_s,
        "steps": args.steps,
        "ml_steps": args.ml_steps,
        "ok": False,
        "calls": None,
        "calls_before_run": None,
        "calls_during_run": None,
        "calls_validation": None,
        "wall_used_s": None,
        "error": None,
        "converged": None,
        "library_converged": None,
        "slurm": slurm_record(),
        "source": {
            "catlearn": "https://github.com/SUNCAT-Center/CatLearn",
            "commit": "6a307f32dbef18da9cd848f632d082b8e4f117b1",
        },
    }
    if args.catlearn_root is not None:
        rec["catlearn_root"] = str(args.catlearn_root)

    def write() -> None:
        seal_campaign_acceptance(rec)
        apply_run_accounting(rec)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(rec, indent=2) + "\n")

    if args.record_error is not None:
        rec["error"] = args.record_error
        write()
        return 1

    if args.calc_dir is not None:
        sys.path.insert(0, str(args.calc_dir.resolve()))

    if args.preflight:
        MLNEB, api = load_mlneb(args.catlearn_root)
        rec["api"] = api
        rec["catlearn_version"] = package_version("catlearn")
        print("preflight ok", api, rec["catlearn_version"], flush=True)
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
        rec["calls"] = oracle_calls(calc)
        write()
        raise SystemExit(2)

    signal.signal(signal.SIGALRM, on_alarm)
    signal.alarm(args.wall_s)
    t0 = time.perf_counter()
    try:
        if args.catlearn_root is not None:
            ensure_catlearn_scalar_indices(args.catlearn_root)
        MLNEB, api = load_mlneb(args.catlearn_root)
        rec["api"] = api
        rec["catlearn_version"] = package_version("catlearn")
        rec["ase_version"] = package_version("ase")
        rec["fairchem_version"] = package_version("fairchem-core")
        start = read_con(args.reactant)
        end = read_con(args.product)
        for atoms in (start, end):
            bind_charge_spin(atoms, args.charge, args.spin)
        if args.backend == "rgpot":
            if args.engine is None or args.schema is None:
                raise SystemExit("--engine and --schema required for --backend rgpot")
            calc = uma_oracle(
                str(args.model), args.task_name, charge=args.charge, spin=args.spin,
                engine=args.engine, schema=args.schema,
            )
        else:
            calc = uma_oracle(str(args.model), args.task_name, charge=args.charge, spin=args.spin)
        rec["oracle"] = calc.oracle_provenance
        rec["backend"] = calc.oracle_provenance["backend"]
        patch_catlearn_mask()
        patch_catlearn_neb()
        neb, maxstep_applied = construct(MLNEB, start, end, calc, args)
        rec["maxstep_applied"] = maxstep_applied
        if not maxstep_applied:
            rec["maxstep_note"] = (
                "public MLNEB max_step is an uncertainty stop with default 0.25; "
                "--maxstep was not applied"
            )
        before = oracle_calls(calc)
        rec["calls_before_run"] = before
        run_neb(neb, args)
        taken = getattr(neb, "iter", None)
        if isinstance(taken, int):
            rec["acquisition_steps"] = taken
        during = oracle_calls(calc)
        rec["calls_during_run"] = None if during is None or before is None else during - before
        rec["engine_feval"] = getattr(neb, "feval", None)
        rec["library_converged"] = library_converged(neb, args.fmax)
        images = list(getattr(neb, "images", []) or [])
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
            taken = getattr(neb, "iter", None)
            if isinstance(taken, int):
                rec["acquisition_steps"] = taken
        write()
        return 1
    finally:
        signal.alarm(0)
    write()
    return 0 if rec["ok"] else 3


if __name__ == "__main__":
    raise SystemExit(main())
