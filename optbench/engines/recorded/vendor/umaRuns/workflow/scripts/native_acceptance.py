"""Accept force-converged index-one saddles with optional energy constraints."""

import math


def energy_is_acceptable(delta, tolerance):
    return (math.isfinite(delta) and math.isfinite(tolerance)
            and tolerance >= 0.0 and delta <= tolerance)


ACCEPTANCE_RULES = {
    "diagnostic": "force_index",
    "upper_bound": "force_index_reference_upper_bound",
}


def saddle_force_key(record):
    """Return the measured force named in the search convergence test."""
    settings = record.get("settings", {})
    single_ended = record.get("case", {}).get("set") == "birkholz"
    norm = settings.get("force_norm", "l2" if single_ended else "max_force_on_atom")
    return {"l2": "force_l2_eV_per_A",
            "max_force_on_atom": "max_force_eV_per_A"}.get(norm)


def native_saddle_accepted(record, *, reference_energy_rule=None):
    report = record.get("validation", {})
    settings = record.get("settings", {})
    identity = record.get("identity", {})
    energy_rule = (reference_energy_rule if reference_energy_rule is not None
                   else settings.get("reference_energy_rule", "diagnostic"))
    if energy_rule not in ACCEPTANCE_RULES:
        return False
    force_key = saddle_force_key(record)
    if force_key is None:
        return False
    force = report.get(force_key, math.nan)
    tolerance = settings.get("force_tolerance", math.nan)
    return bool(
        record.get("converged", False)
        and math.isfinite(force) and 0.0 <= force <= tolerance
        and math.isfinite(tolerance) and tolerance > 0.0
        and report.get("n_imaginary") == 1
        and report.get("n_unresolved_vibrational_modes") == 0
        and (energy_rule == "diagnostic"
             or energy_is_acceptable(
                 identity.get("delta_eV", math.nan),
                 settings.get("identity_energy_tolerance", math.nan)))
    )


def native_connectivity_accepted(report):
    """Both IRC branches reach measured minima within the saddle sublevel set."""
    branches = report.get("branches", {})
    if set(branches) != {"forward", "reverse"}:
        return False
    return all(branch.get("native_converged", False)
               and branch.get("certified_minimum", False)
               and math.isfinite(branch.get("highest_path_energy_above_saddle_eV", math.nan))
               and branch["highest_path_energy_above_saddle_eV"] <= 1.e-8
               for branch in branches.values())
