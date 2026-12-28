#!/usr/bin/env python3
"""Run a pinned Sella or ML-FSM search with the campaign's native potential."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import signal
import time
import traceback

import numpy as np

from public_gp_runtime import (
    bind_charge_spin, certify_candidate, oracle_calls, package_version,
    read_con, resolve_run_paths, seal_campaign_acceptance, slurm_record, uma_oracle,
)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", choices=("sella", "mlfsm"), required=True)
    parser.add_argument("--label", required=True)
    parser.add_argument("--panel", choices=("baker", "birkholz"), required=True)
    parser.add_argument("--reactant", type=Path, required=True)
    parser.add_argument("--product", type=Path, required=True)
    parser.add_argument("--model", required=True)
    parser.add_argument("--charge", type=int, default=0)
    parser.add_argument("--spin", type=int, default=1)
    parser.add_argument("--task-name", default="omol")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--fmax", type=float, default=0.0514221)
    parser.add_argument("--steps", type=int, default=2000)
    parser.add_argument("--n-images", type=int, default=20)
    parser.add_argument("--wall-s", type=int, default=1200)
    parser.add_argument("--validation-wall-s", type=int, default=540)
    parser.add_argument("--seed", type=int, default=706253457)
    parser.add_argument("--coordinates", choices=("internal", "cartesian"), default="internal")
    parser.add_argument("--fsm-min-nodes", type=int, default=18)
    return parser.parse_args()


def sella_search(atoms, args, work):
    from sella import Sella
    from explicit_options import accepted

    optimizer = Sella(atoms, **accepted(
        Sella,
        logfile=str(work / "optimizer.log"),
        restart=None,
        trajectory=str(work / "search.traj"),
        master=None,
        delta0=0.1,
        sigma_inc=1.15,
        sigma_dec=0.65,
        rho_dec=5.0,
        rho_inc=1.035,
        order=1,
        eig=True,
        eta=0.0001,
        method="prfo",
        gamma=0.1,
        threepoint=False,
        constraints=None,
        constraints_tol=1e-05,
        v0=None,
        internal=args.coordinates == "internal",
        append_trajectory=False,
        rs="mis",
        nsteps_per_diag=3,
        diag_every_n=None,
        hessian_progress=False,
        hessian_function=None,
        optimize_cell=False,
        cell_mask=None,
        exp_cell_factor=None,
        scalar_pressure=0.0,
        smax=None,
        allow_fragments=False,
        niggli=False,
        refine_initial_hessian=False,
        save_hessian=None,
        exact_geodesic=True,
        max_cpu_threads=1,
        hessian_delta=0.0001,
    ))
    stopped = bool(optimizer.run(fmax=args.fmax, steps=args.steps))
    return atoms, stopped, {
        "sella_version": package_version("sella"),
        "coordinates": args.coordinates, "order": 1,
        "initial_mode": "library_default", "iterations": optimizer.nsteps,
    }


def mlfsm_search(start, end, calc, args, work):
    from ase.mep.dimer import DimerControl, MinModeAtoms, MinModeTranslate
    from ase.parallel import world
    from mlfsm.cos import FreezingString
    from mlfsm.opt import CartesianOptimizer

    string = FreezingString(start, end, args.fsm_min_nodes, "ric", 100, 0.0)
    optimizer = CartesianOptimizer(calc, "L-BFGS-B", 2, 3, 0.3)
    started = time.perf_counter()
    while string.growing:
        string.grow()
        string.optimize(optimizer)
    nodes = list(string.r_string) + list(reversed(string.p_string))
    energies = list(string.r_energy) + list(reversed(string.p_energy))
    for index, energy in enumerate(energies):
        if energy is None:
            atoms = nodes[index].copy()
            bind_charge_spin(atoms, args.charge, args.spin)
            atoms.calc = calc
            energies[index] = float(atoms.get_potential_energy())
    peak = int(np.argmax(energies))
    guess = nodes[peak].copy()
    bind_charge_spin(guess, args.charge, args.spin)
    guess.calc = calc
    seed_calls = oracle_calls(calc)
    details = {
        "mlfsm_version": package_version("mlfsm"),
        "path_preparation_calls": seed_calls,
        "path_preparation_wall_s": time.perf_counter() - started,
        "path_images": len(nodes), "peak_image": peak,
        "fsm_settings": {"minimum_nodes": args.fsm_min_nodes, "interpolation": "ric",
                         "optimizer": "L-BFGS-B", "maxiter": 2, "maxls": 3, "dmax": 0.3},
        "refinement": "ASE dimer", "random_seed": args.seed,
    }
    with DimerControl(
        logfile=str(work / "dimer.log"),
        eigenmode_logfile=None,
        comm=world,
        eigenmode_method="dimer",
        f_rot_min=0.1,
        f_rot_max=1.00,
        max_num_rot=1,
        trial_angle=3.141592653589793 / 4.0,
        trial_trans_step=0.001,
        maximum_translation=0.1,
        cg_translation=True,
        use_central_forces=True,
        dimer_separation=0.0001,
        initial_eigenmode_method="displacement",
        extrapolate_forces=False,
        displacement_method="gauss",
        gauss_std=0.1,
        order=1,
        mask=None,
        displacement_center=None,
        displacement_radius=None,
        number_of_displacement_atoms=None,
    ) as control:
        mode = MinModeAtoms(
            guess, control, eigenmodes=None, random_seed=args.seed, comm=world,
        )
        mode.displace(
            displacement_vector=None, mask=None, method=None,
            displacement_center=None, radius=None, number_of_atoms=None,
            gauss_std=None, mic=True, log=True,
        )
        with MinModeTranslate(mode, logfile=str(work / "optimizer.log"),
                              trajectory=str(work / "search.traj")) as optimizer:
            stopped = bool(optimizer.run(fmax=args.fmax, steps=args.steps))
            details["iterations"] = optimizer.nsteps
        details["refinement_calls"] = oracle_calls(calc) - seed_calls
        return mode.atoms, stopped, details


def validate_search(rec, atoms, calc, work, *, stopped, search_wall_s):
    rec["search_calls"] = oracle_calls(calc)
    rec["search_wall_s"] = search_wall_s
    rec["optimizer_stop"] = {
        "optimizer": rec["engine"], "stopped": stopped,
        "force_threshold": rec["fmax"],
    }
    started = time.perf_counter()
    certify_candidate(rec, atoms, work)
    rec["validation_wall_s"] = time.perf_counter() - started
    validation_calls = rec.get("validation_calls")
    rec["calls_validation"] = validation_calls
    rec["calls"] = rec["total_oracle_calls"] = (
        rec["search_calls"] + validation_calls
        if rec["search_calls"] is not None and validation_calls is not None else None
    )
    seal_campaign_acceptance(rec)


def main():
    args = parse_args()
    resolve_run_paths(args)
    work = args.work_dir
    work.mkdir(parents=True, exist_ok=True)
    rec = {
        "label": args.label, "panel": args.panel, "engine": args.method,
        "method": args.method, "backend": "rgpot", "model": args.model,
        "charge": args.charge, "spin": args.spin, "task_name": args.task_name,
        "fmax": args.fmax, "steps": args.steps, "wall_s": args.wall_s,
        "validation_timeout_s": args.validation_wall_s, "slurm": slurm_record(),
        "ok": False, "accepted": None, "error": None,
    }
    calc = None
    started = time.perf_counter()

    def timeout(_signum, _frame):
        raise TimeoutError("search wall budget exhausted")

    signal.signal(signal.SIGALRM, timeout)
    signal.alarm(args.wall_s)
    try:
        np.random.seed(args.seed)
        start, end = read_con(args.reactant), read_con(args.product)
        for atoms in (start, end):
            bind_charge_spin(atoms, args.charge, args.spin)
        calc = uma_oracle(args.model, args.task_name, charge=args.charge, spin=args.spin)
        rec["oracle"] = calc.oracle_provenance
        os.chdir(work)
        if args.method == "sella":
            start.calc = calc
            candidate, stopped, details = sella_search(start, args, work)
        else:
            candidate, stopped, details = mlfsm_search(start, end, calc, args, work)
        rec.update(details)
        signal.alarm(0)
        validate_search(rec, candidate, calc, work, stopped=stopped,
                        search_wall_s=time.perf_counter() - started)
    except Exception as exc:
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["traceback"] = traceback.format_exc()
        rec.setdefault("search_calls", oracle_calls(calc) if calc is not None else None)
        rec.setdefault("search_wall_s", time.perf_counter() - started)
    finally:
        signal.alarm(0)
        rec["wall_used_s"] = time.perf_counter() - started
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(rec, indent=2) + "\n")
    return 0 if rec["accepted"] else 3


if __name__ == "__main__":
    raise SystemExit(main())
