#!/usr/bin/env python3
"""Certify a baseline method's saddle with the procedure the GP records use.

The GP campaign records decide acceptance with ``validate_saddle.analyze_saddle``
(central finite-difference Hessian from forces, displacement 0.01 A, rigid
motion projected out, frequency tolerance 50 cm^-1): the saddle is accepted
when the maximum atomic force norm is below the force tolerance and the
Hessian has exactly one resolved negative eigenvalue with none unresolved.
This module runs that same function on a baseline's final geometry so every
method is certified by one procedure. The force evaluations it spends are
counted by the caller's counting calculator and reported apart from the
search calls.

The validator source is not vendored here; it is read from a gpr_optim source
tree (``<root>/scripts/validate_saddle.py``), the tree the native campaign
stages, and its SHA-256 is recorded with the result.
"""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

DISPLACEMENT = 0.01
FREQUENCY_TOLERANCE = 50.0


def summarise(report: dict, calls: int, fmax_tol: float, source_sha256: str) -> dict:
    """Reduce an ``analyze_saddle`` report to the fields a result row carries."""
    first_order = bool(report["is_first_order_saddle"])
    fmax = float(report["max_force_eV_per_A"])
    return {
        "validation_calls": int(calls),
        "val_fmax_eV_A": fmax,
        "val_n_imaginary": int(report["n_imaginary"]),
        "val_n_unresolved": int(report["n_unresolved_vibrational_modes"]),
        "val_first_order": first_order,
        "val_energy_eV": float(report["energy_eV"]),
        "val_accepted": bool(first_order and fmax < fmax_tol),
        "val_displacement_A": DISPLACEMENT,
        "val_frequency_tolerance_cm_inv": FREQUENCY_TOLERANCE,
        "validator_sha256": source_sha256,
    }


def load_validator(root: Path):
    """Import ``analyze_saddle`` from a gpr_optim source tree; return it and its digest."""
    src = Path(root) / "scripts" / "validate_saddle.py"
    if not src.is_file():
        raise FileNotFoundError("validator source missing: %s" % src)
    sys.path.insert(0, str(src.parent))
    from validate_saddle import analyze_saddle  # type: ignore

    return analyze_saddle, hashlib.sha256(src.read_bytes()).hexdigest()


def validate(atoms, counter, root: Path, fmax_tol: float) -> dict:
    """Run the GP-record validator on ``atoms`` whose calculator is ``counter``.

    ``counter`` is a counting calculator exposing ``n_calls``; the difference
    in that count across the analysis is the validation cost.
    """
    analyze_saddle, digest = load_validator(root)
    atoms.calc = counter
    before = counter.n_calls
    report = analyze_saddle(atoms, DISPLACEMENT, FREQUENCY_TOLERANCE)
    return summarise(report, counter.n_calls - before, fmax_tol, digest)


def endpoint_barriers(counter, reactant, product, ts_energy: float, charge: int, spin: int) -> dict:
    """Forward and reverse barriers of a saddle from the endpoints' energies.

    ``counter`` is a counting calculator; the two evaluations are reported as
    ``endpoint_calls`` and are not part of any arm's search or validation count.
    """
    energies = []
    before = counter.n_calls
    for atoms in (reactant, product):
        atoms = atoms.copy()
        atoms.info.update({"charge": charge, "spin": spin})
        atoms.calc = counter
        energies.append(float(atoms.get_potential_energy()))
    return {
        "reactant_energy_eV": energies[0], "product_energy_eV": energies[1],
        "forward_barrier_eV": ts_energy - energies[0],
        "reverse_barrier_eV": ts_energy - energies[1],
        "endpoint_calls": counter.n_calls - before,
    }
