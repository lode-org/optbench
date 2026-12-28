#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Run one Baker cell with a plain ASE climbing-image NEB on the campaign oracle.

The band has 18 interior images between the staged endpoints, an
image-dependent pair-potential (IDPP) initial path, the improved tangent, a
climbing image from the first iteration and FIRE with ASE's defaults. No
surrogate is involved: every band iteration evaluates every interior image.

The stop is the test every other arm of the comparison is held to: the
largest Cartesian atomic force on the climbing image, from the oracle forces
without the band projection, at or below ``--fmax``. It is measured at every
iteration and ends the search at the first iteration where it holds
(``ase_cineb_band.relax_band``). A search that reaches ``--steps`` first is
recorded as not converged with the count it reached.

The oracle is the packaged UMA model through the rgpot engine, the one the GP
boards and the other public arms use. ``search_calls`` counts every oracle
evaluation of the search, the two endpoints included; ``call_accounting``
splits it. The returned band is re-measured and its crest certified with the
campaign validator, and those evaluations are counted apart from the search.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import os
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ase_cineb_band import (  # noqa: E402
    CLIMBING_IMAGE_MAX_ATOM,
    CRITERIA,
    CallTally,
    climbing_image_force,
    relax_band,
    write_trace,
)

ENGINE = "ase_cineb"
FIRE_SETTINGS = ("dt", "maxstep", "dtmax", "Nmin", "finc", "fdec", "astart", "fa",
                 "downhill_check")


def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--label", required=True)
    p.add_argument("--panel", default="baker")
    p.add_argument("--reactant", type=Path, required=True)
    p.add_argument("--product", type=Path, required=True)
    p.add_argument("--model", required=True)
    p.add_argument("--task-name", default="omol")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--spin", type=int, default=1)
    p.add_argument("--engine", type=Path, required=True)
    p.add_argument("--schema", type=Path, required=True)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--work-dir", type=Path, default=None)
    p.add_argument("--fmax", type=float, default=0.0514221)
    p.add_argument("--interior-images", type=int, default=18)
    p.add_argument("--spring", type=float, default=5.0)
    p.add_argument("--steps", type=int, default=1000,
                   help="cap on band iterations; a run that reaches it is not converged")
    p.add_argument("--wall-s", type=float, default=2400.0,
                   help="stop iterating after this many seconds; recorded as not converged")
    p.add_argument("--validation-wall-s", type=float, default=540.0)
    return p.parse_args(argv)


def band_images(start, end, interior: int):
    """Copies of the reactant between the two endpoints, before interpolation."""
    return [start, *[start.copy() for _ in range(interior)], end]


def max_pair_distance(images) -> float:
    """Largest interatomic distance over the interior images."""
    import numpy as np

    span = 0.0
    for atoms in images[1:-1]:
        delta = atoms.positions[:, None, :] - atoms.positions[None, :, :]
        span = max(span, float(np.linalg.norm(delta, axis=-1).max()))
    return span


def optimizer_settings(optimizer) -> dict:
    settings = {"name": type(optimizer).__name__}
    for name in FIRE_SETTINGS:
        if hasattr(optimizer, name):
            settings[name] = getattr(optimizer, name)
    return settings


def stop_record(outcome: dict, fmax: float, steps: int) -> dict:
    kinds = {"criterion": "converged", "iteration_cap": "iteration_cap",
             "wall": "wall", "call_cap": "evaluation_cap"}
    reasons = {
        "criterion": "The climbing-image force met the threshold at iteration %d, the first "
                     "iteration where it held." % outcome["iterations"],
        "iteration_cap": "The iteration cap of %d was reached without the climbing-image "
                         "force meeting the threshold." % steps,
        "wall": "The search wall budget ended before the climbing-image force met the "
                "threshold.",
        "call_cap": "The evaluation cap was reached before the climbing-image force met "
                    "the threshold.",
    }
    return {
        "kind": kinds[outcome["reason"]],
        "reason": reasons[outcome["reason"]],
        "criterion": CLIMBING_IMAGE_MAX_ATOM,
        "criterion_detail": CRITERIA[CLIMBING_IMAGE_MAX_ATOM],
        "threshold_eV_per_A": fmax,
        "final_value_eV_per_A": outcome["final_value"],
        "first_iteration_criterion_held": outcome["first_iteration_criterion_held"],
        "checked_every_iteration": True,
        "stop_test_calls": outcome["stop_test_calls"],
    }


def search(start, end, calc, args, work: Path, rec: dict):
    """Build the band, relax it and record the search. Returns the images."""
    from ase.mep import NEB
    from ase.optimize import FIRE

    from public_gp_runtime import oracle_calls

    images = band_images(start, end, args.interior_images)
    tally = CallTally(lambda: oracle_calls(calc), len(images))
    for index, image in enumerate(images):
        image.calc = tally.bind(index, copy.copy(calc))
    neb = NEB(images, k=args.spring, climb=True, method="improvedtangent", parallel=False, remove_rotation_and_translation=False, world=None, allow_shared_calculator=False, precon=None)
    neb.interpolate(method="idpp", mic=False, apply_constraint=None)
    rec["calls_before_run"] = oracle_calls(calc)
    optimizer = FIRE(
        neb, restart=None, logfile=None, trajectory=None, dt=0.1, maxstep=0.2,
        dtmax=1.0, Nmin=5, finc=1.1, fdec=0.5, astart=0.1, fa=0.99, a=0.1,
        downhill_check=False, position_reset_callback=None,
    )
    rec["settings"] = {
        "interior_images": args.interior_images,
        "spring_eV_per_A2": args.spring,
        "tangent": "improvedtangent",
        "climbing_image": "from the first iteration",
        "initial_path": "idpp",
        "optimizer": optimizer_settings(optimizer),
        "iteration_cap": args.steps,
    }
    outcome = relax_band(
        optimizer, lambda: climbing_image_force(neb), args.fmax, args.steps,
        calls=lambda: oracle_calls(calc), wall_s=args.wall_s,
    )
    trace = outcome.pop("trace")
    write_trace(work / "trace.csv", trace)
    last = trace[-1]
    rec.update({
        "iterations": outcome["iterations"],
        "search_converged": outcome["converged"],
        "library_converged": outcome["converged"],
        "climbing_image": last["climbing_image"],
        "climbing_image_fmax": last["value"],
        "climbing_image_energy_eV": last["climbing_image_energy_eV"],
        "band_projected_fmax": last["band_projected_fmax"],
        "max_pair_A": max_pair_distance(images),
        "calls_during_run": oracle_calls(calc) - rec["calls_before_run"],
        "call_accounting": tally.accounting(),
        "stop": stop_record(outcome, args.fmax, args.steps),
        "trace": {"file": "trace.csv",
                  "sha256": hashlib.sha256((work / "trace.csv").read_bytes()).hexdigest(),
                  "rows": len(trace)},
    })
    return images, outcome


def main(argv=None) -> int:
    args = parse_args(argv)
    from public_gp_runtime import (
        bind_charge_spin,
        oracle_calls,
        package_version,
        read_con,
        resolve_run_paths,
        seal_campaign_acceptance,
        slurm_record,
        uma_oracle,
        validate_public_path,
    )

    resolve_run_paths(args)
    rec = {
        "label": args.label,
        "engine": ENGINE,
        "backend": "rgpot",
        "panel": args.panel,
        "band": "ci-neb",
        "neb_family": "ci-neb",
        "oci_neb": False,
        "model": args.model,
        "task_name": args.task_name,
        "charge": args.charge,
        "spin": args.spin,
        "fmax": args.fmax,
        "n_images": args.interior_images + 2,
        "steps": args.steps,
        "wall_s": args.wall_s,
        "validation_timeout_s": args.validation_wall_s,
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
        "oracle_threads": os.environ.get("OMP_NUM_THREADS"),
    }

    def write() -> None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(rec, indent=2) + "\n")

    work = args.work_dir or (args.out.parent / "search")
    work.mkdir(parents=True, exist_ok=True)
    rec["work_dir"] = str(work)
    calc = None
    t0 = time.perf_counter()
    try:
        rec["ase_version"] = package_version("ase")
        rec["numpy_version"] = package_version("numpy")
        rec["torch_version"] = package_version("torch")
        start = read_con(args.reactant)
        end = read_con(args.product)
        for atoms in (start, end):
            bind_charge_spin(atoms, args.charge, args.spin)
        calc = uma_oracle(str(args.model), args.task_name, charge=args.charge,
                          spin=args.spin, engine=args.engine, schema=args.schema)
        rec["oracle"] = calc.oracle_provenance
        import torch

        rec["torch_threads"] = torch.get_num_threads()
        rec["setup_wall_s"] = time.perf_counter() - t0
        images, outcome = search(start, end, calc, args, work, rec)
        from ase.io import write as write_images

        write_images(work / "band.traj", images)
    except Exception as exc:
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["traceback"] = traceback.format_exc()
        rec["wall_used_s"] = time.perf_counter() - t0
        rec["calls"] = oracle_calls(calc)
        seal_campaign_acceptance(rec)
        write()
        return 1
    try:
        validate_public_path(rec, images, calc, work,
                             optimizer_stopped=outcome["converged"],
                             search_wall_s=outcome["wall_s"])
    except Exception as exc:
        # The search record above is complete; only the certificate is missing.
        rec["validation_error"] = f"{type(exc).__name__}: {exc}"
        rec["validation_traceback"] = traceback.format_exc()
    rec["optimizer_stop"]["detail"] = CRITERIA[CLIMBING_IMAGE_MAX_ATOM]
    rec["optimizer_stop"]["criterion"] = CLIMBING_IMAGE_MAX_ATOM
    rec["wall_used_s"] = time.perf_counter() - t0
    rec["wall_accounting"] = (
        "search_wall_s is the band relaxation alone, from the first force "
        "evaluation to the stop; setup_wall_s is reading inputs and loading "
        "the oracle; wall_used_s also includes the initial path and validation."
    )
    write()
    return 0 if rec["ok"] else 3


if __name__ == "__main__":
    raise SystemExit(main())
