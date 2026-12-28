#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Relax an ASE climbing-image band until a stated force criterion holds.

The criterion is measured once per optimizer iteration, the initial path
included, on the forces the optimizer already evaluated for the current
positions. The search ends at the first iteration where the measured value
is at or below the threshold. ASE's own stop, the maximum projected band
force over every image, is disabled with ``fmax=0`` so it cannot end a run
before or after the stated criterion.

Each image has its own calculator cache, and the caches share one oracle
and one evaluation counter. The count therefore includes whatever ASE
evaluates, the two fixed endpoints as well as the interior images.
"""
from __future__ import annotations

import time

import numpy as np
from ase.calculators.calculator import all_changes

CLIMBING_IMAGE_MAX_ATOM = "climbing_image_max_atomic_force"
BAND_FREE_ATOM_L2 = "interior_image_free_atom_l2"

CRITERIA = {
    CLIMBING_IMAGE_MAX_ATOM: (
        "Largest Cartesian force norm over the atoms of the climbing image, "
        "from the oracle forces without the band projection."
    ),
    BAND_FREE_ATOM_L2: (
        "Largest Euclidean norm, over the interior images, of the projected "
        "band force on the unconstrained atoms."
    ),
}


def max_atomic_force(forces) -> float:
    """Largest Euclidean norm of a per-atom force vector."""
    forces = np.asarray(forces, dtype=float).reshape(-1, 3)
    return float(np.sqrt((forces**2).sum(axis=1)).max())


class CallTally:
    """Evaluations per band image, read from the shared evaluation counter."""

    def __init__(self, total, n_images: int):
        self.total = total
        self.per_image = [0] * n_images

    def bind(self, index: int, calc):
        """Count the evaluations of ``calc`` against image ``index``."""
        inner = calc.calculate

        def calculate(atoms=None, properties=("energy",), system_changes=all_changes):
            before = self.total()
            try:
                return inner(atoms, properties, system_changes)
            finally:
                self.per_image[index] += self.total() - before

        calc.calculate = calculate
        return calc

    def accounting(self) -> dict:
        endpoints = self.per_image[0] + self.per_image[-1]
        interior = sum(self.per_image[1:-1])
        return {
            "endpoints": endpoints,
            "interior_images": interior,
            "per_image": list(self.per_image),
            "included": (
                "Every energy-and-force evaluation of the oracle during the "
                "search: the interior images at every iteration and the two "
                "fixed endpoints, which ASE evaluates once for the improved "
                "tangent. The initial-path interpolation uses no oracle "
                "evaluation."
            ),
        }


def climbing_image_force(neb) -> dict:
    """The stated Baker criterion on the current, already evaluated band."""
    images = neb.images
    energies = [float(image.get_potential_energy()) for image in images[1:-1]]
    index = 1 + int(np.argmax(energies))
    value = max_atomic_force(images[index].get_forces())
    projected = max_atomic_force(neb.get_forces())
    if int(neb.imax) != index:
        raise RuntimeError(
            f"ASE climbs image {int(neb.imax)} and the highest interior image is {index}"
        )
    return {
        "value": value,
        "climbing_image": index,
        "climbing_image_energy_eV": energies[index - 1],
        "band_projected_fmax": projected,
    }


def interior_free_atom_l2(neb, fixed) -> dict:
    """Largest free-atom projected-force norm over the interior images."""
    forces = neb.get_forces()
    n = neb.natoms
    free = ~np.asarray(fixed, dtype=bool)
    norms = [
        float(np.linalg.norm(forces[i * n:(i + 1) * n][free]))
        for i in range(neb.nimages - 2)
    ]
    energies = [float(image.get_potential_energy()) for image in neb.images[1:-1]]
    index = 1 + int(np.argmax(energies))
    return {
        "value": max(norms),
        "climbing_image": index,
        "climbing_image_energy_eV": energies[index - 1],
        "worst_image": 1 + int(np.argmax(norms)),
    }


def relax_band(optimizer, measure, threshold: float, max_iterations: int, *,
               calls=None, call_cap: int | None = None,
               wall_s: float | None = None) -> dict:
    """Step ``optimizer`` until ``measure()['value'] <= threshold``.

    ``measure`` reads the band at the optimizer's current positions. It runs
    after the optimizer evaluated those positions, so a nonzero difference of
    ``calls()`` across it would mean the stop test itself spent evaluations;
    that difference is recorded per iteration.

    A run that reaches ``max_iterations``, ``call_cap`` or ``wall_s`` first is
    returned as not converged with the iteration and evaluation count it
    reached.
    """
    if max_iterations < 0:
        raise ValueError("the iteration cap must not be negative")
    started = time.perf_counter()
    trace = []
    reason = "iteration_cap"
    converged = False
    for _ in optimizer.irun(fmax=0.0, steps=max_iterations):
        before = calls() if calls is not None else None
        row = measure()
        after = calls() if calls is not None else None
        row = {
            "iteration": int(optimizer.nsteps),
            "calls": after,
            "stop_test_calls": None if before is None else after - before,
            **row,
        }
        trace.append(row)
        if row["value"] <= threshold:
            converged = True
            reason = "criterion"
            break
        if call_cap is not None and after is not None and after >= call_cap:
            reason = "call_cap"
            break
        if wall_s is not None and time.perf_counter() - started >= wall_s:
            reason = "wall"
            break
    held = [row["iteration"] for row in trace if row["value"] <= threshold]
    return {
        "converged": converged,
        "reason": reason,
        "iterations": int(optimizer.nsteps),
        "final_value": trace[-1]["value"] if trace else None,
        "first_iteration_criterion_held": held[0] if held else None,
        "stop_test_calls": (sum(row["stop_test_calls"] for row in trace)
                            if calls is not None else None),
        "wall_s": time.perf_counter() - started,
        "trace": trace,
    }


def write_trace(path, trace) -> None:
    """One row per iteration: what the stop test measured and the count so far."""
    import csv

    fields = []
    for row in trace:
        fields += [key for key in row if key not in fields]
    with open(path, "w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(trace)
