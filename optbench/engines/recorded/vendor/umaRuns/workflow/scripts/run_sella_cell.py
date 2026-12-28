#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["ase>=3.23", "numpy", "sella", "torch", "fairchem-core"]
# ///
"""Run one cell with Sella's order-1 saddle optimizer on the campaign potential.

Settings are Sella's own: ``Sella(atoms, order=1, internal=True)`` with the
package defaults for trust radius, Hessian updates and the iterative
eigensolver.

Convergence mapping. Sella's stop test (sella/peswrapper.py ``converged``) is
``max_i ||P g_i|| < fmax`` and a constraint residual below 1e-5, where ``g_i``
is the force on atom ``i`` and ``P`` projects out constraints. This run has
no constraints, so ``P`` is the identity and the test is the maximum atomic
force norm, the quantity the board reports. ``fmax`` is therefore passed as
the board tolerance itself (0.0514221 eV/A); the two criteria coincide and
no rescaling is applied. The final force is recomputed and recorded from the
atoms, not from Sella's log.

Starts. ``midpoint``: the straight Cartesian midpoint of the two endpoints,
no oracle call. ``fsm-guess``: the freezing-string peak node written by the
fsm arm (``fsm_guess.xyz``); the string's wrapper calls are added to the
reported total as ``seed_calls`` so the single-ended cost includes the guess.

Counting. ``calls`` is calculator invocations during the Sella run (``total_calls``
adds ``seed_calls``). Acceptance uses the same certificate as the GP records
(validate_baseline_saddle.py); its force evaluations are ``validation_calls``
and are not in ``calls``.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))


def start_geometry(reactant, product, start, guess_cell):
    """Return (atoms, seed_calls) for the requested start."""
    if start == "midpoint":
        atoms = reactant.copy()
        atoms.set_positions(0.5 * (reactant.get_positions() + product.get_positions()))
        return atoms, 0
    from ase.io import read

    atoms = read(Path(guess_cell) / "fsm_guess.xyz")
    summary = json.loads((Path(guess_cell) / "summary.json").read_text())
    return atoms, int(summary["fsm_wrapper_calls"])


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reactant", type=Path, required=True)
    ap.add_argument("--product", type=Path, required=True)
    ap.add_argument("--model", default="uma-s-1p1")
    ap.add_argument("--task", default="omol")
    ap.add_argument("--fmax", type=float, default=0.0514221)
    ap.add_argument("--charge", type=int, default=0)
    ap.add_argument("--spin", type=int, default=1)
    ap.add_argument("--steps", type=int, default=2000)
    ap.add_argument("--start", choices=("midpoint", "fsm-guess"), default="midpoint")
    ap.add_argument("--guess-cell", type=Path, default=None)
    ap.add_argument("--validator-root", type=Path, default=None)
    ap.add_argument("--threads", type=int, default=1,
                    help="torch intra-op threads for the oracle (rgpot package)")
    ap.add_argument("--box", type=float, default=25.0,
                    help="cubic molecular box the package was traced in")
    ap.add_argument("--cell", type=Path, required=True)
    args = ap.parse_args(argv)
    if args.start == "fsm-guess" and args.guess_cell is None:
        ap.error("--start fsm-guess needs --guess-cell")
    return args


def main(argv=None) -> int:
    args = parse_args(argv)
    from ase.io import read
    from sella import Sella
    from explicit_options import accepted
    from uma_baker24_fsm_ric import counting_calculator

    atoms, seed_calls = start_geometry(read(args.reactant), read(args.product),
                                       args.start, args.guess_cell)
    atoms.info.update({"charge": args.charge, "spin": args.spin})
    from baseline_oracle import make_oracle

    base = make_oracle(args.model, args.task, args.charge, args.spin, threads=args.threads, box=args.box)
    calc = counting_calculator(base)
    atoms.calc = calc
    t0 = time.monotonic()
    opt = Sella(atoms, **accepted(
        Sella,
        logfile=str(args.cell / "sella.log"),
        restart=None,
        trajectory=None,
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
        internal=True,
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
    stopped = bool(opt.run(fmax=args.fmax, steps=args.steps))
    wall = time.monotonic() - t0
    calls = calc.n_calls
    fmax_atom = float(np.linalg.norm(atoms.get_forces(), axis=1).max())
    out = {
        "ok": stopped and fmax_atom < args.fmax,
        "converged": stopped and fmax_atom < args.fmax,
        "calls": calls,
        "seed_calls": seed_calls,
        "total_calls": calls + seed_calls,
        "fmax_atom_eV_A": fmax_atom,
        "start": args.start,
        "sella_order": 1,
        "sella_internal": True,
        "wall_s": round(wall, 2),
        "oracle_threads": args.threads,
    }
    if args.validator_root is not None:
        from validate_baseline_saddle import validate

        final = atoms.copy()
        final.info.update({"charge": args.charge, "spin": args.spin})
        out.update(validate(final, counting_calculator(base), args.validator_root,
                            args.fmax))
    from ase.io import write as ase_write

    ase_write(args.cell / "saddle.xyz", atoms)
    if "val_energy_eV" in out:
        from validate_baseline_saddle import endpoint_barriers

        out.update(endpoint_barriers(counting_calculator(base), read(args.reactant),
                                     read(args.product), out["val_energy_eV"],
                                     args.charge, args.spin))
    (args.cell / "sella_result.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps(out, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
