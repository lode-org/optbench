#!/usr/bin/env python3
"""Run one intrinsic reaction coordinate branch of a retained saddle.

OptBench starts this driver. The branch calls rgsaddle_irc_step through
trace_branch. A request with surface uma uses the case potential. A request
with surface well uses the analytic double well and names that surface.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from validate_native_connectivity import trace_branch


def _well(position):
    """Analytic double well. The retained campaign does not use this surface."""
    point = np.asarray(position, dtype=float).ravel()
    gradient = np.array(point, copy=True)
    gradient[0] = 4.0 * point[0] * (point[0] ** 2 - 1.0)
    energy = (point[0] ** 2 - 1.0) ** 2 + 0.5 * float(point[1:] @ point[1:])
    return float(energy), gradient


def open_surface(request):
    """The surface the request names. uma is the retained campaign."""
    kind = str(request["surface"])
    if kind == "well":
        return _well, None
    if kind != "uma":
        raise ValueError("the IRC surface must be uma or well")
    source = Path(request["source_root"])
    sys.path.insert(0, str(source / "scripts"))
    from ase.io import read
    from rgpot_uma_calculator import UmaEngineCalculator

    atoms = read(request["saddle_con"])
    calculator = UmaEngineCalculator(
        Path(request["model"]), Path(request["engine"]), Path(request["schema"]),
        charge=request["charge"], spin=request["spin"], task=request["task"])
    atoms.calc = calculator

    def evaluate(position):
        atoms.set_positions(np.asarray(position, dtype=float).reshape(-1, 3))
        calculator.calculate(atoms)
        energy = calculator.results["energy"]
        gradient = -np.asarray(calculator.results["forces"], dtype=float).reshape(-1).copy()
        return float(energy), gradient

    return evaluate, calculator


def run_branch(request, direction, dx, force_tolerance, max_steps):
    """One branch. The library session and rgsaddle_irc_step stay inside it."""
    named = request.get("source_root")
    if named:
        # The tracer reads baker_irc_rg from the source this request names.
        baselines = str(Path(named) / "bench/baselines")
        if baselines not in sys.path:
            sys.path.insert(0, baselines)
    surface, calculator = open_surface(request)
    try:
        branch = trace_branch(
            surface,
            np.asarray(request["positions_A"], dtype=float),
            np.asarray(request["masses_amu"], dtype=float),
            np.asarray(request["mode_cartesian"], dtype=float),
            Path(request["library"]),
            direction=direction,
            dx=dx,
            force_tolerance=force_tolerance,
            max_steps=max_steps,
        )
    finally:
        if calculator is not None:
            calculator.close()
    branch["oracle_calls"] = int(branch["oracle_calls"])
    branch["max_force_eV_per_A"] = float(branch["max_force_eV_per_A"])
    branch["converged"] = bool(branch["native_converged"])
    return branch


def write_branch(path, branch):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(branch, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--request", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--direction", type=int, default=None)
    parser.add_argument("--dx", type=float, default=None)
    parser.add_argument("--max-steps", type=int, default=None)
    parser.add_argument("--force-tolerance", type=float, default=None)
    args = parser.parse_args(argv)
    request = json.loads(args.request.read_text(encoding="utf-8"))
    direction = int(request["direction"] if args.direction is None else args.direction)
    dx = float(request["dx"] if args.dx is None else args.dx)
    force_tolerance = float(
        request["force_tolerance"] if args.force_tolerance is None else args.force_tolerance)
    max_steps = int(request["max_steps"] if args.max_steps is None else args.max_steps)
    branch = run_branch(request, direction, dx, force_tolerance, max_steps)
    write_branch(args.output, branch)
    print(json.dumps({
        "converged": branch["converged"],
        "oracle_calls": branch["oracle_calls"],
        "max_force_eV_per_A": branch["max_force_eV_per_A"],
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
