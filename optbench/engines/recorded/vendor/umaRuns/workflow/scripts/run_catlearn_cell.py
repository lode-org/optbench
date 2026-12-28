#!/usr/bin/env python3
"""Run one Baker cell with DTU CatLearn ML-NEB on the campaign oracle.

The package is used with its own defaults (15 images, climbing image on,
FIRE for the surrogate relaxation, 1000 surrogate steps per iteration), IDPP
interpolation as the package's examples use, and the campaign force tolerance.
``--steps`` is the package's maximum number of oracle evaluations: a run that
reaches it without the package reporting convergence is recorded as not
converged at that cap, with the calls it spent, and is never a call count to
convergence.

The oracle is the packaged UMA model through the rgpot engine, the one the GP
boards use. The returned point is the last evaluated climbing-image
candidate; it is certified with the same Hessian validator as every other
arm (validate_baseline_saddle.py), and those force evaluations are
``validation_calls``, apart from ``calls``. ``calls`` counts every oracle
evaluation including the two endpoint energies.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from ase.calculators.calculator import all_changes

sys.path.insert(0, str(Path(__file__).resolve().parent))


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reactant", type=Path, required=True)
    ap.add_argument("--product", type=Path, required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--task", default="omol")
    ap.add_argument("--fmax", type=float, default=0.0514221)
    ap.add_argument("--charge", type=int, default=0)
    ap.add_argument("--spin", type=int, default=1)
    ap.add_argument("--steps", type=int, default=500,
                    help="cap on oracle evaluations inside the package's loop")
    ap.add_argument("--wall-s", type=float, default=2400.0,
                    help="stop evaluating after this many seconds; recorded as not converged")
    ap.add_argument("--ml-steps", type=int, default=1000)
    ap.add_argument("--n-images", type=int, default=15)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--box", type=float, default=25.0)
    ap.add_argument("--validator-root", type=Path, default=None)
    ap.add_argument("--cell", type=Path, required=True)
    return ap.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)
    from ase.io import read
    from baseline_oracle import make_oracle
    from uma_baker24_fsm_ric import counting_calculator

    from catlearn.activelearning.mlneb import MLNEB

    base = make_oracle(args.model, args.task, args.charge, args.spin,
                       threads=args.threads, box=args.box)
    calc = counting_calculator(base)
    start, end = read(args.reactant), read(args.product)
    for atoms in (start, end):
        atoms.info.update({"charge": args.charge, "spin": args.spin})
        atoms.calc = calc
        atoms.get_potential_energy()
        atoms.get_forces()
    t0 = time.monotonic()
    deadline = t0 + args.wall_s
    real_calculate = calc.calculate

    def guarded(atoms=None, properties=None, system_changes=all_changes):
        if time.monotonic() > deadline:
            raise TimeoutError("wall budget exhausted")
        return real_calculate(atoms, properties, system_changes)

    calc.calculate = guarded
    mlneb = MLNEB(start=start, end=end, ase_calc=calc, n_images=args.n_images,
                  neb_interpolation="idpp", verbose=False, seed=1)
    timed_out = False
    try:
        reached = bool(mlneb.run(fmax=args.fmax, steps=args.steps, ml_steps=args.ml_steps))
    except TimeoutError:
        reached, timed_out = False, True
    wall = time.monotonic() - t0
    calls = calc.n_calls
    candidate = mlneb.candidate.copy() if reached else None
    if candidate is not None:
        candidate.info.update({"charge": args.charge, "spin": args.spin})
        candidate.calc = None
    out = {
        "ok": reached,
        "converged": reached,
        "stopped_at_cap": (not reached) and (timed_out or mlneb.get_number_of_steps() >= args.steps),
        "stopped_at_wall": timed_out,
        "calls": calls,
        "steps": int(mlneb.get_number_of_steps()),
        "steps_cap": args.steps,
        "n_images": args.n_images,
        "wall_s": round(wall, 2),
        "oracle_threads": args.threads,
        "true_fmax_eV_A": float(getattr(mlneb, "true_fmax", float("nan"))),
    }
    if args.validator_root is not None and reached:
        from validate_baseline_saddle import validate

        out.update(validate(candidate, counting_calculator(base), args.validator_root, args.fmax))
    if candidate is not None:
        from ase.io import write as ase_write

        ase_write(args.cell / "saddle.xyz", candidate)
        if "val_energy_eV" in out:
            from validate_baseline_saddle import endpoint_barriers

            # The endpoint energies were evaluated before the search; their cached
            # values give the barriers without further calls.
            e0, e1 = start.get_potential_energy(), end.get_potential_energy()
            out.update({"reactant_energy_eV": float(e0), "product_energy_eV": float(e1),
                        "forward_barrier_eV": out["val_energy_eV"] - float(e0),
                        "reverse_barrier_eV": out["val_energy_eV"] - float(e1),
                        "endpoint_calls": 0})
    (args.cell / "mlneb_result.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps(out, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
