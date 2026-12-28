#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Run one OptBench Pt(111) heptamer pair with a plain ASE climbing-image NEB.

The pair is one reactant--product start of the OptBench ``neb/Pt-heptamer``
minima archive: 343 Pt atoms in an orthorhombic periodic cell, 168 fixed and
175 free. The potential is the energy-shifted Morse potential of that
collection: De = 0.7102 eV, a = 1.6047 1/Angstrom, re = 2.897 Angstrom,
cutoff 9.5 Angstrom, minimum image.

The band has eight interior images, a linear minimum-image initial path, a
spring constant of 5 eV/Angstrom^2, the improved tangent and the climbing
image from the first iteration. L-BFGS takes steps of at most 0.2 Angstrom.
The stop is the OptBench force test: every interior image has a Euclidean
norm of the projected band force on the free atoms at or below 0.01
eV/Angstrom. It is measured at every iteration and ends the search at the
first iteration where it holds. The cap is 10000 evaluations.

``search_calls`` counts every energy-and-force evaluation, the two fixed
endpoints included, which ASE evaluates once each.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
import traceback
from importlib.metadata import version
from pathlib import Path

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

import numpy as np  # noqa: E402
from ase import Atoms  # noqa: E402
from ase.calculators.calculator import Calculator, all_changes  # noqa: E402
from ase.constraints import FixAtoms  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ase_cineb_band import (  # noqa: E402
    BAND_FREE_ATOM_L2,
    CRITERIA,
    CallTally,
    interior_free_atom_l2,
    relax_band,
    write_trace,
)

ENGINE = "ase_cineb"
DE = 0.7102
A_MORSE = 1.6047
RE = 2.897
CUTOFF = 9.5
PHI_CUT = DE * (
    np.exp(-2.0 * A_MORSE * (CUTOFF - RE)) - 2.0 * np.exp(-A_MORSE * (CUTOFF - RE))
)
FIXED_ATOMS = 168
FREE_ATOMS = 175


class MorsePt(Calculator):
    """Energy-shifted Morse potential, minimum image, orthorhombic cell."""

    implemented_properties = ["energy", "forces"]

    def __init__(self, counter):
        super().__init__()
        self.counter = counter

    def calculate(self, atoms=None, properties=("energy", "forces"),
                  system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.counter[0] += 1
        pos = atoms.get_positions()
        cell = atoms.cell.diagonal()
        delta = pos[:, None, :] - pos[None, :, :]
        delta -= cell * np.round(delta / cell)
        dist = np.linalg.norm(delta, axis=-1)
        ii, jj = np.triu_indices(len(pos), 1)
        rr = dist[ii, jj]
        keep = rr < CUTOFF
        ii, jj, rr = ii[keep], jj[keep], rr[keep]
        disp = delta[ii, jj]
        exp1 = np.exp(-A_MORSE * (rr - RE))
        phi = DE * (exp1 * exp1 - 2.0 * exp1)
        dphi = 2.0 * A_MORSE * DE * exp1 * (1.0 - exp1)
        pair = -dphi[:, None] * (disp / rr[:, None])
        forces = np.zeros_like(pos)
        np.add.at(forces, ii, pair)
        np.add.at(forces, jj, -pair)
        self.results = {"energy": float(np.sum(phi - PHI_CUT)), "forces": forces}


def read_con(path):
    """Read an eOn con file of one Pt component: positions, cell, fixed mask."""
    lines = Path(path).read_text().splitlines()
    cell = np.array([float(v) for v in lines[2].split()[:3]])
    counts = [int(v) for v in lines[7].split()]
    first = next(j for j, line in enumerate(lines) if line.startswith("Coordinates")) + 1
    rows = [line.split() for line in lines[first:] if len(line.split()) >= 4]
    if len(rows) != sum(counts):
        raise ValueError(f"{path} has {len(rows)} atoms, header says {sum(counts)}")
    positions = np.array([[float(v) for v in row[:3]] for row in rows])
    fixed = np.array([int(float(row[3])) != 0 for row in rows], dtype=bool)
    return positions, cell, fixed


def atoms_from_con(path):
    positions, cell, fixed = read_con(path)
    atoms = Atoms(["Pt"] * len(positions), positions=positions, cell=cell, pbc=True)
    atoms.set_constraint(FixAtoms(mask=fixed))
    return atoms, fixed


def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--label", required=True)
    p.add_argument("--panel", default="heptamer")
    p.add_argument("--reactant", type=Path, required=True)
    p.add_argument("--product", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--work-dir", type=Path, default=None)
    p.add_argument("--force-l2", type=float, default=0.01)
    p.add_argument("--interior-images", type=int, default=8)
    p.add_argument("--spring", type=float, default=5.0)
    p.add_argument("--max-move", type=float, default=0.2)
    p.add_argument("--call-cap", type=int, default=10000,
                   help="cap on evaluations; a run that reaches it is not converged")
    return p.parse_args(argv)


def search(reactant, product, fixed, args, work: Path) -> dict:
    from ase.mep import NEB
    from ase.optimize import LBFGS

    counter = [0]
    images = [reactant, *[reactant.copy() for _ in range(args.interior_images)], product]
    tally = CallTally(lambda: counter[0], len(images))
    for index, image in enumerate(images):
        image.calc = tally.bind(index, MorsePt(counter))
    neb = NEB(images, climb=True, k=args.spring, method="improvedtangent", parallel=False, remove_rotation_and_translation=False, world=None, allow_shared_calculator=False, precon=None)
    neb.interpolate(method="linear", mic=True, apply_constraint=True)
    before = counter[0]
    optimizer = LBFGS(
        neb, restart=None, logfile=None, trajectory=None, maxstep=args.max_move,
        memory=100, damping=1.0, alpha=70.0, use_line_search=False,
    )
    outcome = relax_band(
        optimizer, lambda: interior_free_atom_l2(neb, fixed), args.force_l2,
        args.call_cap, calls=lambda: counter[0], call_cap=args.call_cap,
    )
    trace = outcome.pop("trace")
    write_trace(work / "trace.csv", trace)
    last = trace[-1]
    kinds = {"criterion": "converged", "iteration_cap": "iteration_cap",
             "call_cap": "evaluation_cap", "wall": "wall"}
    return {
        "calls_before_run": before,
        "search_calls": counter[0],
        "calls": counter[0],
        "search_wall_s": outcome["wall_s"],
        "iterations": outcome["iterations"],
        "converged": outcome["converged"],
        "search_converged": outcome["converged"],
        "max_l2": last["value"],
        "climbing_image": last["climbing_image"],
        "climbing_image_energy_eV": last["climbing_image_energy_eV"],
        "call_accounting": tally.accounting(),
        "optimizer_stop": {"optimizer": "ase.optimize.LBFGS",
                           "stopped": outcome["converged"],
                           "force_threshold": args.force_l2,
                           "criterion": BAND_FREE_ATOM_L2,
                           "detail": CRITERIA[BAND_FREE_ATOM_L2]},
        "stop": {
            "kind": kinds[outcome["reason"]],
            "criterion": BAND_FREE_ATOM_L2,
            "criterion_detail": CRITERIA[BAND_FREE_ATOM_L2],
            "threshold_eV_per_A": args.force_l2,
            "final_value_eV_per_A": outcome["final_value"],
            "first_iteration_criterion_held": outcome["first_iteration_criterion_held"],
            "checked_every_iteration": True,
            "stop_test_calls": outcome["stop_test_calls"],
        },
        "settings": {
            "interior_images": args.interior_images,
            "spring_eV_per_A2": args.spring,
            "tangent": "improvedtangent",
            "climbing_image": "from the first iteration",
            "initial_path": "linear, minimum image, constraints applied",
            "optimizer": {"name": "LBFGS", "maxstep": args.max_move},
            "evaluation_cap": args.call_cap,
        },
        "trace": {"file": "trace.csv",
                  "sha256": hashlib.sha256((work / "trace.csv").read_bytes()).hexdigest(),
                  "rows": len(trace)},
    }


def main(argv=None) -> int:
    args = parse_args(argv)
    rec = {
        "label": args.label,
        "engine": ENGINE,
        "panel": args.panel,
        "band": "ci-neb",
        "fmax": args.force_l2,
        "n_images": args.interior_images + 2,
        "potential": {"name": "energy-shifted Morse", "De_eV": DE, "a_per_A": A_MORSE,
                      "re_A": RE, "cutoff_A": CUTOFF, "shift_eV": float(PHI_CUT)},
        "ok": False,
        "calls": None,
        "converged": None,
        "error": None,
        "ase_version": version("ase"),
        "numpy_version": version("numpy"),
        "oracle_threads": os.environ.get("OMP_NUM_THREADS"),
    }
    work = args.work_dir or (args.out.parent / "search")
    work.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    status = 0
    try:
        reactant, fixed = atoms_from_con(args.reactant)
        product, fixed_product = atoms_from_con(args.product)
        if not np.array_equal(fixed, fixed_product):
            raise ValueError("the fixed masks of the two endpoints differ")
        if fixed.sum() != FIXED_ATOMS or (~fixed).sum() != FREE_ATOMS:
            raise ValueError(f"{int(fixed.sum())} fixed and {int((~fixed).sum())} free atoms, "
                             f"expected {FIXED_ATOMS} and {FREE_ATOMS}")
        rec.update(search(reactant, product, fixed, args, work))
        rec["ok"] = bool(rec["converged"])
    except Exception as exc:
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["traceback"] = traceback.format_exc()
        status = 1
    rec["wall_used_s"] = time.perf_counter() - started
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(rec, indent=2) + "\n")
    return status if status else (0 if rec["ok"] else 3)


if __name__ == "__main__":
    raise SystemExit(main())
