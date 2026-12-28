"""Uniform saddle check for every string-family method.

The pass is the published 0.5.0 saddle certificate: maximum atomic force
at or below 0.0514221 eV/A, exactly one imaginary mode, and no unresolved
vibrational mode. The Hessian is the 0.01 A Cartesian stencil. An unresolved
mode is refined with the same four-gradient complement the publication uses.
Connectivity is recorded separately and is not part of this pass.
"""
from __future__ import annotations

import numpy as np

FMAX = 0.0514221


def judge(saddle, reactant, product, case):
    """Published saddle certificate. Connectivity is left pending."""
    import os
    import sys

    sys.path.insert(0, os.environ.get("GPR_CALC_DIR", "/src/gpridge-src/scripts"))
    from validate_saddle import analyze_saddle

    saved = np.asarray(saddle.positions, dtype=float).copy()

    def refine(positions):
        gradients = []
        for point in positions:
            saddle.set_positions(np.asarray(point, dtype=float).reshape(-1, 3))
            gradients.append((-np.asarray(saddle.get_forces(), dtype=float)).ravel())
        saddle.set_positions(saved)
        return np.asarray(gradients, dtype=float)

    report = analyze_saddle(
        saddle, displacement=0.01, frequency_tolerance=50.0, refinement_evaluator=refine)
    saddle.set_positions(saved)
    fmax = report["max_force_eV_per_A"]
    n_imag = report["n_imaginary"]
    unresolved = report["n_unresolved_vibrational_modes"]
    delta = float(saddle.get_potential_energy()) - float(case["panel_energy_eV"])
    reasons = []
    if fmax is None or fmax > FMAX:
        reasons.append(f"max force {fmax} eV/A")
    if n_imag != 1:
        reasons.append(f"imaginary modes {n_imag}")
    if unresolved:
        reasons.append(f"unresolved modes {unresolved}")
    return {
        "fmax_achieved": fmax,
        "hessian_step_A": 0.01,
        "n_imag": n_imag,
        "n_unresolved": unresolved,
        "frequencies_cm_inv": report["frequencies_cm_inv"][:12],
        "delta_E_vs_panel": delta,
        "distinct_valid_saddle": bool(not reasons and abs(delta) > 1e-3),
        "connectivity": None,
        "certificate": "saddle_force_index",
        "passed": not reasons,
        "error": "; ".join(reasons) if reasons else None,
    }
