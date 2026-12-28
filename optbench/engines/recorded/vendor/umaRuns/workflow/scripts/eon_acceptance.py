"""Final acceptance for an eOn saddle, the same rule as the native boards.

``native_saddle_accepted`` is the decision. A pinned campaign manifest
that sets ``force_norm`` uses that norm for every cell in the manifest,
Baker and Birkholz alike. Every campaign manifest under ``umaRuns/config``
sets ``max_force_on_atom``. The Birkholz Cartesian L2 default applies only
when the manifest omits ``force_norm``.

The optimizer's own stop is recorded beside the acceptance result.
The configured ``convergence_metric`` determines which force norm is
compared with ``converged_force``.

A measured Hessian uses ``validate_native_saddle`` when the native build
ships ``libreadcon_db.so``. That path includes the stencil and the
index refinement. Without the library the measurement is not invented.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))

from native_acceptance import native_saddle_accepted

LIBRARY = "lib/libreadcon_db.so"
# The two paper campaigns. Both set force_norm and force_tolerance.
PAPER_MANIFESTS = {
    "baker": "native_baker_paper_c555918f7.json",
    "birkholz": "native_birkholz_paper_c555918f7.json",
}


def config_dir() -> Path:
    return Path(__file__).resolve().parents[2] / "config"


def paper_document(set_name: str, directory: Path | None = None) -> dict:
    """The pinned paper manifest for this panel, keys included."""
    try:
        name = PAPER_MANIFESTS[set_name]
    except KeyError as error:
        raise ValueError("paper manifest is defined for baker and birkholz") from error
    path = (directory or config_dir()) / name
    document = json.loads(path.read_text())
    missing = [key for key in ("force_norm", "force_tolerance") if key not in document]
    if missing:
        raise ValueError("%s omits %s; the L2 fallback is not for this file" % (name, ", ".join(missing)))
    return document


def paper_settings(set_name: str, directory: Path | None = None) -> dict:
    """Acceptance settings copied from that manifest, norm included."""
    return settings_for(paper_document(set_name, directory))


def campaign_settings_ready(numerics: dict) -> dict:
    """The eOn campaign block, expressed as a native manifest fragment."""
    manifest = {
        "force_tolerance": numerics.get("force_tolerance", numerics["fmax"]),
        "reference_energy_rule": numerics.get("reference_energy_rule", "diagnostic"),
        "identity_energy_tolerance": numerics.get("identity_energy_tolerance", 0.05),
    }
    if numerics.get("force_norm"):
        manifest["force_norm"] = numerics["force_norm"]
    return settings_for(manifest)


def settings_for(manifest: dict | None, tolerance: float | None = None) -> dict:
    """Settings ``native_saddle_accepted`` reads. An omitted norm stays omitted."""
    manifest = manifest or {}
    if tolerance is None:
        tolerance = manifest.get("force_tolerance", 0.0514221)
    settings = {
        "force_tolerance": float(tolerance),
        "reference_energy_rule": manifest.get("reference_energy_rule", "diagnostic"),
        "identity_energy_tolerance": float(manifest.get("identity_energy_tolerance", 0.05)),
    }
    if "force_norm" in manifest and manifest["force_norm"]:
        settings["force_norm"] = manifest["force_norm"]
    return settings


def effective_force_norm(set_name: str, settings: dict) -> str:
    """The norm the native rule will apply, including its set default."""
    if "force_norm" in settings:
        return settings["force_norm"]
    return "l2" if set_name == "birkholz" else "max_force_on_atom"


def eon_optimizer_stop(job: str, threshold: float, stopped: bool,
                       reason, reason_text, metric: str = "norm") -> dict:
    """Record the configured eOn stop separately from saddle acceptance."""
    quantities = {
        "norm": "Euclidean norm",
        "max_atom": "maximum norm over atoms",
    }
    if metric not in quantities:
        raise ValueError(f"unsupported eOn convergence metric: {metric}")
    force = "projected band force" if job == "neb" else "dimer force"
    detail = (
        f"eOn convergence_metric={metric}: {quantities[metric]} of the "
        f"{force}, compared with converged_force"
    )
    return {
        "optimizer": "eon",
        "job": job,
        "quantity": metric,
        "threshold": threshold,
        "stopped": bool(stopped),
        "termination_reason": reason,
        "termination_reason_text": reason_text,
        "detail": detail,
    }


def decide(set_name: str, settings: dict, validation: dict | None,
           optimizer_stopped: bool, identity: dict | None = None) -> tuple[bool, dict]:
    """Return the native decision and the record it was given."""
    record = {
        "case": {"set": set_name},
        "converged": bool(optimizer_stopped),
        "settings": settings,
        "validation": validation or {},
        "identity": identity or {},
    }
    return native_saddle_accepted(record), record


def measure_native_saddle(saddle_dir, record, build, campaign, spec, model,
                          engine, timeout: float):
    """Run ``validate_native_saddle`` when the native library is present.

    Returns ``(report, note)``. ``report`` is None when the measurement
    cannot be the native one. The note says why.
    """
    if not build:
        return None, "no native build; validate_native_saddle was not run"
    library = Path(build) / LIBRARY
    if not library.is_file():
        return None, "no %s; validate_native_saddle was not run" % library
    try:
        from run_native_case import validate_native_saddle
    except ImportError as error:
        return None, "validate_native_saddle unavailable: %s" % error
    args = SimpleNamespace(
        build=Path(build), campaign_config=campaign or {"potential": "uma"},
        timeout=timeout, case_deadline=None,
    )
    report = validate_native_saddle(
        args, spec, model, engine, Path(saddle_dir), record)
    return report, "validate_native_saddle"
