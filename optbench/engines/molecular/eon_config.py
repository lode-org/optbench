"""eOn client configuration for the molecular engines."""

from __future__ import annotations

import json
from pathlib import Path


BANDS = {
    "plain": (False, False),
    "cineb": (True, False),
    "ocineb": (True, True),
}


def band_flags(band: str) -> tuple[bool, bool]:
    try:
        return BANDS[band]
    except KeyError as error:
        raise ValueError(
            "band must be plain, cineb, or ocineb; climbing_image_method "
            "alone is cineb"
        ) from error


def _bool(value: bool) -> str:
    return "true" if value else "false"


def config_text(job, model, charge, spin, engine, fmax, images, maxit, seed,
                band="cineb", dimer_improved=True):
    """INI for the pinned eonclient. Both NEB flags are always written."""
    lines = [
        "[Main]",
        "job = %s" % ("nudged_elastic_band" if job == "neb" else "saddle_search"),
        "random_seed = %d" % seed,
        "",
        "[Potential]",
        "potential = rgpot",
        "",
        "[RgpotPot]",
        "backend = uma",
        "model_path = %s" % model,
        "task_name = omol",
        "charge = %d" % charge,
        "multiplicity = %d" % spin,
        "engine_path = %s" % engine,
        "",
        "[Optimizer]",
        "opt_method = lbfgs",
        "max_iterations = %d" % maxit,
        "converged_force = %r" % fmax,
        "convergence_metric = norm",
        "",
    ]
    if job == "neb":
        climbing, mmf = band_flags(band)
        lines += [
            "[Nudged Elastic Band]",
            "images = %d" % images,
            "climbing_image_method = %s" % _bool(climbing),
            "ci_mmf = %s" % _bool(mmf),
            "initializer = sidpp",
            "minimize_endpoints = false",
            "",
        ]
    else:
        lines += [
            "[Saddle Search]",
            "min_mode_method = dimer",
            "client_displace_type = load",
            "displace_magnitude = 0.01",
            "",
            "[Dimer]",
            "improved = %s" % _bool(dimer_improved),
            "opt_method = cg",
            "",
        ]
    return "\n".join(lines)


def read_results(path: Path) -> dict:
    """``results.dat`` is ``value key``. The value may contain spaces."""
    out = {}
    if not path.is_file():
        return out
    for line in path.read_text().splitlines():
        parts = line.split()
        if len(parts) < 2:
            continue
        key = parts[-1]
        value = line[:line.rfind(key)].strip()
        if value:
            out[key] = value
    return out


def direction_text(reactant_positions, product_positions) -> str:
    """Endpoint difference, one atom per line, for ``direction.dat``."""
    if len(reactant_positions) != len(product_positions):
        raise ValueError("endpoint atom counts differ")
    rows = []
    for left, right in zip(reactant_positions, product_positions):
        rows.append("%.17g %.17g %.17g" % (
            right[0] - left[0], right[1] - left[1], right[2] - left[2]))
    return "\n".join(rows) + "\n"


def start_geometry(reactant, product, start, guess_cell):
    """Return ``(atoms, seed_calls)``. The midpoint costs no oracle call."""
    if start == "midpoint":
        atoms = reactant.copy()
        atoms.set_positions(0.5 * (reactant.get_positions() + product.get_positions()))
        return atoms, 0
    from ase.io import read

    guess = Path(guess_cell)
    atoms = read(guess / "fsm_guess.xyz", index=-1, format="xyz", parallel=False)
    summary = json.loads((guess / "summary.json").read_text())
    return atoms, int(summary["fsm_wrapper_calls"])


def phase_calls(res: dict) -> dict:
    """Search versus preparation. A missing counter stays null."""
    def as_int(key):
        raw = res.get(key)
        if raw is None:
            return None
        return int(float(raw))

    total = as_int("total_force_calls")
    search = as_int("force_calls_neb")
    if search is None:
        search = as_int("force_calls_saddle")
    preparation = None
    if total is not None and search is not None and total >= search:
        preparation = total - search
    return {"calls": total, "search_calls": search, "preparation_calls": preparation}


