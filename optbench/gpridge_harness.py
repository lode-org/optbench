"""Ranked GPRidge searches counted by the harness.

GPNEB and GPDimer evaluate an ASE calculator. gp_minimize evaluates
:func:`counting_oracle`. Every potential evaluation, including the
endpoints, passes that boundary. The independent stationary-point check
is recorded as ``verify_calls`` and does not spend the cap.

OCI-NEB is ``GPNEB.run``, which calls ``run_ocineb``. CI-NEB is the
classical climbing image on the true potential. GP-NEB is ``gp_neb``.
"""

from __future__ import annotations

import json
import os
import platform
import tarfile
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np
from ase.calculators.calculator import Calculator, all_changes

from .campaign import geometry_archive, load_template, resolve_problem
from .counter import ForceCallCap, HarnessCounter, attach_ase_counter
from .engines.common import band_settings, lattice, pair_seed, registry_pin, require_pin, run_jobs, write_campaign
from .failures import classify_failure
from .pes import evaluate as evaluate_band
from .rgsaddle_band import vibrational_index

_FD_STEP = 1e-5
_EIGEN_TOL = 1e-6
_CATALOG_SEED = 20261015


def counting_oracle(evaluate, counter: HarnessCounter, snapshot=None, timing_log=None):
    """One harness charge for each ``gp_minimize`` oracle entry.

    The refused call at the cap is not counted. The returned gradient is
    ``dE/dx``. When a snapshot path is set, the true-call count is written
    by the same helper the calculator jobs use.
    """
    import time

    previous = time.perf_counter() if (snapshot or timing_log) else 0.0

    def oracle(x):
        nonlocal previous
        flat = np.ascontiguousarray(np.asarray(x, dtype=np.float64).reshape(-1))
        try:
            counter.charge((float(counter.calls + counter.verify_calls),))
        except ForceCallCap as exc:
            raise RuntimeError("force-call cap") from exc
        if snapshot or timing_log:
            started = time.perf_counter()
            since_prev = started - previous
        energy, gradient = evaluate(flat)
        if snapshot or timing_log:
            finished = time.perf_counter()
            previous = finished
            _record_true_calls(
                counter,
                snapshot,
                timing_log,
                since_prev=since_prev,
                pes_s=finished - started,
            )
        grad = np.ascontiguousarray(np.asarray(gradient, dtype=np.float64).reshape(-1))
        if grad.size != flat.size:
            raise ValueError("oracle gradient length does not match the coordinates")
        return float(energy), grad

    return oracle


def _serial() -> None:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"
    try:
        from gpridge._core import set_library_serial

        set_library_serial(True)
    except Exception:
        pass


def _public_error(exc: BaseException) -> str:
    text = f"{type(exc).__name__}: {exc}"
    kept = [token for token in text.split() if "/" not in token and "\\" not in token]
    return " ".join(kept)[:300]


def _cap_text(exc: BaseException) -> bool:
    text = f"{type(exc).__name__}: {exc}"
    return "force-call cap" in text or "ForceCallCap" in text


def _bootstrap(problem: dict) -> int:
    scoring = (problem.get("scoring") or {}).get("v2") or {}
    return int(scoring.get("bootstrap_seed", _CATALOG_SEED))


def _machine() -> dict:
    model = "unspecified"
    try:
        for line in Path("/proc/cpuinfo").read_text(encoding="utf-8", errors="replace").splitlines():
            if line.lower().startswith("model name"):
                model = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    return {
        "cpu_model": model,
        "cpu_count": os.cpu_count(),
        "system": platform.system(),
        "machine": platform.machine(),
        "python": platform.python_version(),
        "compiler": platform.python_compiler(),
    }


def _parameters(method: str, problem: dict, budget: dict | None = None) -> dict:
    import gpridge

    row = {
        "method": method,
        "bootstrap_seed": _bootstrap(problem),
        "seed_rule": "pair_seed of the start name and the problem bootstrap seed",
        "library_version": gpridge.__version__,
        **_machine(),
    }
    for key, value in (budget or {}).items():
        row[key] = value
    build = str(os.environ.get("OPTBENCH_GPRIDGE_BUILD") or "")
    if build and "library_build" not in row:
        row["library_build"] = build
    return row


def _library_build(template: dict) -> str:
    """Template label, or the process environment when a run uses a patched library."""
    named = str((template.get("gpridge") or {}).get("library_build") or "")
    if named:
        return named
    return str(os.environ.get("OPTBENCH_GPRIDGE_BUILD") or "")


def _campaign_comment(template: dict, text: str) -> str:
    lines = []
    if template.get("ranked") is False:
        lines.append("ranked false")
    build = _library_build(template)
    if build:
        lines.append(f"library_build {build}")
    body = text if text.endswith("\n") else text + "\n"
    if not lines:
        return body
    return "\n".join(lines) + "\n" + body


class BandCalc(Calculator):
    """Band potential. One ``calculate`` stores energy and forces."""

    implemented_properties = ["energy", "forces"]

    def __init__(self, kind: str, box):
        super().__init__()
        self.kind = kind
        self.box = None if box is None else np.asarray(box, dtype=np.float64)

    def calculate(self, atoms=None, properties=("energy", "forces"), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        energy, gradient = evaluate_band(self.kind, np.asarray(atoms.positions), self.box)
        self.results["energy"] = float(energy)
        self.results["forces"] = -np.asarray(gradient, dtype=np.float64)


class FnCalc(Calculator):
    """``(positions) -> (energy, dE/dx)``. Forces stored with the energy are ``-dE/dx``."""

    implemented_properties = ["energy", "forces"]

    def __init__(self, function):
        super().__init__()
        self.function = function

    def calculate(self, atoms=None, properties=("energy", "forces"), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        energy, gradient = self.function(np.asarray(atoms.positions, dtype=np.float64))
        self.results["energy"] = float(energy)
        self.results["forces"] = -np.asarray(gradient, dtype=np.float64)


def _atoms(positions, free, box, numbers, pbc):
    from ase import Atoms
    from ase.constraints import FixAtoms

    coords = np.asarray(positions, dtype=np.float64).reshape(-1, 3)
    atoms = Atoms(
        numbers=np.asarray(numbers, dtype=int),
        positions=coords,
        cell=lattice(box, coords),
        pbc=pbc,
    )
    frozen = np.flatnonzero(~np.asarray(free, dtype=bool))
    if frozen.size:
        atoms.set_constraint(FixAtoms(indices=[int(index) for index in frozen]))
    return atoms


def _moving_config(flat: np.ndarray):
    import gpridge

    coords = np.ascontiguousarray(np.asarray(flat, dtype=np.float64).reshape(-1))
    count = coords.size // 3
    cfg = gpridge.AtomsConfiguration()
    row = coords.reshape(1, -1)
    cfg.positions = row.copy()
    cfg.is_frozen = np.zeros((1, count), dtype=np.uint8)
    cfg.id = np.arange(count, dtype=np.uint32).reshape(1, -1)
    cfg.atomic_nrs = np.ones((1, count), dtype=np.int32)
    gpridge.initialize_atoms_config(cfg, np.zeros(count, dtype=np.uint32), row, -1.0, 1)
    return cfg


_BUDGET_INT = (
    "gp_train_iter",
    "max_iter",
    "hp_max_iter",
    "num_iter",
    "num_bigiter",
    "report_level",
    "fps_history",
    "max_training_points",
    "timeout",
    "wall_seconds",
)
_BUDGET_FLOAT = (
    "actdist_fro",
    "gp_sigma2",
    "jitter_sigma2",
    "sigma2",
    "prior_nu",
    "prior_mu",
    "prior_s2",
    "tolerance_func",
    "tolerance_sol",
    "spring_constant",
    "spring_constant_min",
)
_BUDGET_TEXT = (
    "library_build",
    "model_profile",
    "hyperparameter_mode",
    "prior_mean_statistic",
    "arithmetic",
    "mode",
)
_BUDGET_BOOL = (
    "hssvd",
    "active_posterior",
    "seed_full_chain",
    "use_sidpp",
    "use_idpp",
    "climbing_image_converged_only",
    "verbose",
)
_PARAM_KEYS = (
    "max_iter",
    "num_iter",
    "num_bigiter",
    "report_level",
    "fps_history",
    "actdist_fro",
    "gp_sigma2",
    "jitter_sigma2",
    "sigma2",
    "prior_nu",
    "prior_mu",
    "prior_s2",
    "tolerance_func",
    "tolerance_sol",
)


def _budget(template: dict) -> dict:
    """Published settings present on the template. An empty dict leaves the library defaults."""
    block = template.get("gpridge") or {}
    budget: dict = {}
    for key in _BUDGET_INT:
        if block.get(key) is not None:
            budget[key] = int(block[key])
    for key in _BUDGET_FLOAT:
        if block.get(key) is not None:
            budget[key] = float(block[key])
    for key in _BUDGET_TEXT:
        if block.get(key):
            budget[key] = str(block[key])
    for key in _BUDGET_BOOL:
        if key in block and block.get(key) is not None:
            budget[key] = bool(block[key])
    return budget


def _gaussian_process(budget: dict | None):
    """A process whose parameter dict carries the template's published GP settings.

    The dimer driver refits from its own parameter dict. That dict is separate
    and is patched in ``_patch_dimer_budget``.
    """
    from gpridge import GaussianProcess
    from gpridge._api import default_gpr_parameters

    params = default_gpr_parameters()
    _overlay_gp(params, budget or {})
    return GaussianProcess(gpr_params=params)


def _overlay_gp(params: dict, budget: dict) -> None:
    """Copy the published GP numbers onto a parameter dict.

    ``max_iter`` is the hyperparameter refit cap. ``hp_max_iter`` is the same
    field under the older template name and is used only when ``max_iter`` is
    absent. ``num_bigiter`` is also written by the dimer driver from ``steps``.
    """
    if "max_iter" in budget:
        params["max_iter"] = int(budget["max_iter"])
    elif "hp_max_iter" in budget:
        params["max_iter"] = int(budget["hp_max_iter"])
    for key in _PARAM_KEYS:
        if key == "max_iter" or key not in budget:
            continue
        value = budget[key]
        params[key] = int(value) if key in {"num_iter", "num_bigiter", "report_level", "fps_history"} else value


def _patch_dimer_budget(budget: dict) -> None:
    """Apply the published GP numbers inside the dict the dimer driver builds.

    ``GPDimer.run`` copies ``default_parameters`` and ``canonical_dimer_parameters``
    and then sets ``T_dimer`` from ``fmax`` and ``num_bigiter`` from ``steps``.
    The caller passes the problem force as ``fmax``. ``steps`` is the published
    outer count when the template sets ``num_bigiter``, otherwise the problem
    call cap. Patching the builders is what reaches the refit and the prior.
    """
    if not budget:
        return
    _arm_profile(budget)
    import gpridge._api as api
    import gpridge._core as core

    if getattr(core, "_optbench_budget", None) == budget:
        return
    orig_default = getattr(core, "_optbench_default_parameters", None) or api.default_parameters
    orig_can = getattr(core, "_optbench_canonical", None) or core.canonical_dimer_parameters
    core._optbench_default_parameters = orig_default
    core._optbench_canonical = orig_can

    def default_parameters():
        params = orig_default()
        _overlay_gp(params, budget)
        return params

    def canonical(level):
        params = orig_can(level)
        _overlay_gp(params, budget)
        return params

    api.default_parameters = default_parameters
    core.canonical_dimer_parameters = canonical
    core._optbench_budget = budget


def _outer_steps(budget: dict, cap: int) -> int:
    """Outer geometry iterations.

    A template ``num_bigiter`` is the published outer count (the dimer file's
    ``maxOuterIterations``). A band template leaves it unset, and ``steps`` is
    then the problem call cap, which is what the band command passes as
    ``--max-iterations``. ``max_oracle_calls`` stays the problem cap either way.
    """
    if "num_bigiter" in budget:
        return int(budget["num_bigiter"])
    return int(cap)


def _hyper_mode(name: str):
    from gpridge._core import HyperparameterOptimizationMode

    text = str(name).strip().lower()
    if text in {"rgmin:lbfgs", "rgmin_lbfgs", "rgmin"}:
        return HyperparameterOptimizationMode.RGMIN_OPT
    if text in {"map_lbfgs", "lbfgs", "bb"}:
        return HyperparameterOptimizationMode.MAP_LBFGS
    if text == "scg":
        return HyperparameterOptimizationMode.SCG
    raise ValueError(f"unknown hyperparameter mode {name}")


def _model_profile(name: str):
    from gpridge._core import GPModelProfile

    text = str(name).strip().lower()
    table = {
        "gprd_zbl": GPModelProfile.GPRD_ZBL,
        "chemgp": GPModelProfile.CHEMGP,
        "extended": GPModelProfile.EXTENDED,
    }
    if text not in table:
        raise ValueError(f"unknown model profile {name}")
    return table[text]


def _prior_statistic(name: str):
    from gpridge._core import PriorMeanStatistic

    text = str(name).strip().lower()
    if text in {"max", "maximum"}:
        return PriorMeanStatistic.Maximum
    if text == "mean":
        return PriorMeanStatistic.Mean
    raise ValueError(f"unknown prior mean statistic {name}")


def _arm_profile(budget: dict) -> None:
    """Re-apply the published mode after ``set_model_profile``.

    ``setModelProfile`` for a classic profile forces SCG. The dimer driver
    calls ``set_model_profile`` after it builds the GP, so the mode, the
    HS-SVD switch, the active posterior and the prior statistic have to be
    set again on that call. The NEB session does the same restore in
    ``applyConfigToGP`` from the config fields.
    """
    import gpridge._core as core

    core._optbench_profile = dict(budget)
    if getattr(core, "_optbench_profile_wrapped", False):
        return
    original = core.GaussianProcessRegression.set_model_profile

    def set_model_profile(self, value):
        original(self, value)
        stored = getattr(core, "_optbench_profile", None) or {}
        if stored.get("hyperparameter_mode"):
            self.set_hyperparameter_optimization_mode(_hyper_mode(stored["hyperparameter_mode"]))
        if "hssvd" in stored:
            self.set_hssvd_backend(bool(stored["hssvd"]))
        if "active_posterior" in stored:
            self.set_active_posterior_refits(bool(stored["active_posterior"]))
        if stored.get("prior_mean_statistic"):
            self.set_prior_mean_statistic(_prior_statistic(stored["prior_mean_statistic"]))
        if "fps_history" in stored:
            self.set_optimization_subset_history(int(stored["fps_history"]))

    core.GaussianProcessRegression.set_model_profile = set_model_profile
    core._optbench_profile_wrapped = True


def _apply_neb(prepared, budget: dict) -> None:
    """Copy the published band flags onto the prepared session."""
    if not budget:
        return
    cfg = prepared.gpneb_config
    if "hssvd" in budget:
        cfg.use_hssvd_solver = bool(budget["hssvd"])
        cfg.use_hssvd_objective_contractions = bool(budget["hssvd"])
    if budget.get("model_profile"):
        cfg.model_profile = _model_profile(budget["model_profile"])
    if budget.get("hyperparameter_mode"):
        cfg.hyperparameter_mode = _hyper_mode(budget["hyperparameter_mode"])
        if str(budget["hyperparameter_mode"]).strip().lower() in {"rgmin:lbfgs", "rgmin_lbfgs", "rgmin"}:
            cfg.rgmin_method = 3
            cfg.rgmin_method_set = True
    if "seed_full_chain" in budget:
        cfg.seed_full_chain = bool(budget["seed_full_chain"])
    if "active_posterior" in budget:
        cfg.active_posterior_refits = bool(budget["active_posterior"])
    if budget.get("prior_mean_statistic"):
        cfg.prior_mean_statistic = _prior_statistic(budget["prior_mean_statistic"])
    if "fps_history" in budget:
        cfg.gp_fps_history = int(budget["fps_history"])
    if str(budget.get("arithmetic") or "") == "library":
        from gpridge._core import LinalgMode

        cfg.linalg_mode = LinalgMode.LIBRARY
    if "use_sidpp" in budget:
        cfg.use_sidpp = bool(budget["use_sidpp"])
    if "use_idpp" in budget:
        cfg.use_idpp = bool(budget["use_idpp"])
    if "spring_constant" in budget:
        cfg.spring_constant = float(budget["spring_constant"])
        cfg.spring_constant_min = float(budget.get("spring_constant_min", budget["spring_constant"]))
    mode = str(budget.get("mode") or "").strip().lower()
    if mode:
        from gpridge._core import NEBMode

        modes = {
            "gp_local": NEBMode.GP_LOCAL,
            "gp_oie": NEBMode.GP_OIE,
            "gp_aie": NEBMode.GP_AIE,
            "oie": NEBMode.OIE,
            "aie": NEBMode.AIE,
            "standard": NEBMode.Standard,
        }
        if mode not in modes:
            raise ValueError(f"unknown band mode {mode}")
        cfg.mode = modes[mode]
    # The native band command always passes climbing on and
    # climbing-image-converged-only false. The Python config defaults the
    # second flag to true.
    cfg.climbing_image = True
    if "climbing_image_converged_only" in budget:
        cfg.climbing_image_converged_only = bool(budget["climbing_image_converged_only"])
    else:
        cfg.climbing_image_converged_only = False


class _AnchoredSizeCap:
    """The dimer's copy of ``RecentAnchoredSizeCapPolicy``.

    The C++ class is file-local to the minimiser. ``retain_training_rows``
    keeps the newest geometry, keeps a second geometry when the cap allows
    it, then fills the rest by farthest-point sampling and returns the
    indices in order. The binding does not pass the minimiser's anchor, so
    this copy has none. The minimiser itself uses the C++ class, which
    anchors the best observed point, through ``max_training_points``.
    """

    def __init__(self, max_size: int):
        self.max_size = int(max_size)

    def retain_training_rows(self, rows):
        count = len(rows)
        if self.max_size <= 0 or count <= self.max_size:
            return list(range(count))
        selected: list[int] = []
        chosen = np.zeros(count, dtype=bool)

        def pick(index: int) -> None:
            if index < 0 or index >= count or chosen[index] or len(selected) >= self.max_size:
                return
            chosen[index] = True
            selected.append(index)

        pick(count - 1)
        if self.max_size >= 2 and len(selected) < 2:
            pick(count - 2)
        stack = np.stack([np.asarray(row, dtype=np.float64).reshape(-1) for row in rows])
        while len(selected) < self.max_size:
            held = np.asarray(selected, dtype=int)
            delta = stack[:, None, :] - stack[None, held, :]
            nearest = np.min(np.sum(delta * delta, axis=2), axis=1)
            nearest[chosen] = -1.0
            nxt = int(np.argmax(nearest))
            if nearest[nxt] < 0.0:
                break
            pick(nxt)
        selected.sort()
        return selected


def _arm_training_cap(budget: dict | None) -> None:
    """Install a newest-row cap when the template sets ``max_training_points``.

    The minimiser reads the same integer from ``MinimizationConfig``. Dimer
    ``execute`` and the band drivers receive it as a training policy.
    """
    import gpridge._core as core

    cap = int((budget or {}).get("max_training_points") or 0)
    core._optbench_training_cap = cap
    if getattr(core, "_optbench_training_wrapped", False):
        return

    def _policy():
        size = int(getattr(core, "_optbench_training_cap", 0) or 0)
        if size <= 0:
            return None
        return _AnchoredSizeCap(size)

    orig_execute = core.AtomicDimer.execute

    def execute(self, *args, **kwargs):
        policy = _policy()
        if policy is not None:
            self.set_training_policy(policy)
        return orig_execute(self, *args, **kwargs)

    def _with_policy(orig):
        def wrapped(*args, **kwargs):
            if kwargs.get("policy") is None:
                policy = _policy()
                if policy is not None:
                    kwargs["policy"] = policy
            return orig(*args, **kwargs)

        return wrapped

    core.AtomicDimer.execute = execute
    core.run_ocineb = _with_policy(core.run_ocineb)
    core.gp_neb = _with_policy(core.gp_neb)
    core._optbench_training_wrapped = True


def _minimize_config(force: float, cap: int, seed: int, budget: dict | None = None):
    import gpridge

    config = gpridge.MinimizationConfig()
    config.conv_tol = float(force)
    config.max_iter = int(cap)
    config.max_oracle_calls = int(cap)
    config.verbose = False
    config.seed = int(seed)
    budget = budget or {}
    if "gp_train_iter" in budget:
        config.gp_train_iter = int(budget["gp_train_iter"])
    if "fps_history" in budget:
        config.fps_history = int(budget["fps_history"])
    if "jitter_sigma2" in budget:
        config.jitter_sigma2 = float(budget["jitter_sigma2"])
    if "hssvd" in budget:
        config.use_hssvd_solver = bool(budget["hssvd"])
    if int(budget.get("max_training_points") or 0) > 0:
        config.max_training_points = int(budget["max_training_points"])
    return config


def _journal(job: dict, record: dict) -> dict:
    path = job.get("journal")
    if not path:
        return record
    import fcntl

    with open(path, "a", encoding="utf-8") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        handle.write(json.dumps(record) + "\n")
        handle.flush()
        fcntl.flock(handle, fcntl.LOCK_UN)
    return record


def _record(
    name: str,
    index: int,
    counter: HarnessCounter,
    reasons: list[str],
    energy,
    force,
    hessian_index,
    expected: int,
    *,
    client,
    library_converged: bool,
    error: str,
    extra: dict | None = None,
) -> dict:
    failure = classify_failure(reasons)
    row = {
        "schema": "optbench.start/v2",
        "start": name,
        "index": int(index),
        "force_calls": int(counter.calls),
        "verify_calls": int(counter.verify_calls),
        "counter": "harness",
        "comparable": True,
        "success": failure is None,
        "failure": failure,
        "reasons": list(reasons),
        "energy": None if energy is None else float(energy),
        "force_norm": None if force is None else float(force),
        "hessian_index": hessian_index,
        "expected_index": int(expected),
        "client_calls": None if client is None else int(client),
        "client_disagreement": client is not None and int(client) != int(counter.calls),
        "library_converged": bool(library_converged),
        "error": error,
        "converged": failure is None,
    }
    if extra:
        row.update(extra)
    return row


def _charged(counter: HarnessCounter, function, coords):
    with counter.verification():
        counter.charge((float(counter.calls + counter.verify_calls),))
        return function(coords)


def _free_hessian(counter: HarnessCounter, function, point, free) -> np.ndarray:
    coords = np.asarray(point, dtype=np.float64).reshape(-1, 3)
    mask = np.asarray(free, dtype=bool)
    base = coords[mask].reshape(-1)
    hessian = np.empty((base.size, base.size), dtype=np.float64)
    for column in range(base.size):
        plus, minus = base.copy(), base.copy()
        plus[column] += _FD_STEP
        minus[column] -= _FD_STEP
        upper, lower = coords.copy(), coords.copy()
        upper[mask] = plus.reshape(-1, 3)
        lower[mask] = minus.reshape(-1, 3)
        high = np.asarray(_charged(counter, function, upper)[1], dtype=np.float64)[mask].reshape(-1)
        low = np.asarray(_charged(counter, function, lower)[1], dtype=np.float64)[mask].reshape(-1)
        hessian[:, column] = (high - low) / (2.0 * _FD_STEP)
    return (hessian + hessian.T) / 2.0


def _judge(counter, function, point, free, force_norm, cap, expected, *, norm: str, project: bool, prefix: list[str]):
    reasons = list(prefix)
    energy = None
    force = None
    hessian_index = None
    mode = None
    calls = int(counter.calls)
    finite = point is not None and np.all(np.isfinite(np.asarray(point)))
    if calls >= cap and "cap" not in reasons:
        reasons.append("cap")
    if "crash" in reasons or not finite:
        if "crash" not in reasons and "cap" not in reasons:
            reasons.append("divergence")
        return reasons, energy, force, hessian_index, mode
    energy, gradient = _charged(counter, function, np.asarray(point, dtype=np.float64))
    gradient = np.asarray(gradient, dtype=np.float64).reshape(-1, 3)
    free_gradient = gradient[np.asarray(free, dtype=bool)]
    if norm == "linf":
        force = float(np.max(np.abs(free_gradient))) if free_gradient.size else float("inf")
    else:
        force = float(np.linalg.norm(free_gradient))
    if energy is None or not np.isfinite(energy) or not np.isfinite(force):
        reasons.append("divergence")
        return reasons, energy, force, hessian_index, mode
    if "cap" in reasons:
        return reasons, energy, force, hessian_index, mode
    if force > float(force_norm):
        reasons.append("force_norm")
        return reasons, energy, force, hessian_index, mode
    hessian = _free_hessian(counter, function, point, free)
    hessian_index = vibrational_index(hessian, np.asarray(point, dtype=np.float64).reshape(-1, 3)[np.asarray(free, dtype=bool)], project)
    _values, vectors = np.linalg.eigh(np.asarray(hessian, dtype=np.float64))
    mode = np.asarray(vectors[:, 0], dtype=np.float64)
    if hessian_index != int(expected):
        reasons.append("hessian_index")
    return reasons, energy, force, hessian_index, mode


def _local_options(budget: dict) -> dict:
    """Paper flags that the periodic local-band record does not already set."""
    from gpridge._core import LinalgMode

    options = {
        "climbing_image_converged_only": bool(budget.get("climbing_image_converged_only", False)),
    }
    if "hssvd" in budget:
        options["use_hssvd_solver"] = bool(budget["hssvd"])
        options["use_hssvd_objective_contractions"] = bool(budget["hssvd"])
    if budget.get("model_profile"):
        options["model_profile"] = _model_profile(budget["model_profile"])
    if budget.get("hyperparameter_mode"):
        options["hyperparameter_mode"] = _hyper_mode(budget["hyperparameter_mode"])
        if str(budget["hyperparameter_mode"]).strip().lower() in {"rgmin:lbfgs", "rgmin_lbfgs", "rgmin"}:
            options["rgmin_method"] = 3
            options["rgmin_method_set"] = True
    if "seed_full_chain" in budget:
        options["seed_full_chain"] = bool(budget["seed_full_chain"])
    if "active_posterior" in budget:
        options["active_posterior_refits"] = bool(budget["active_posterior"])
    if budget.get("prior_mean_statistic"):
        options["prior_mean_statistic"] = _prior_statistic(budget["prior_mean_statistic"])
    if str(budget.get("arithmetic") or "") == "library":
        options["linalg_mode"] = LinalgMode.LIBRARY
    return options


def _run_local_band(reactant, product, calc, job: dict, budget: dict):
    """Relax one periodic band with the library's local pair baseline."""
    from gpridge import GPLocalBand

    initial = "linear"
    if budget.get("use_sidpp"):
        initial = "sidpp"
    elif budget.get("use_idpp"):
        initial = "idpp"
    band = GPLocalBand(
        reactant,
        product,
        calc,
        n_images=int(job["n_interior"]),
        spring_constant=float(budget.get("spring_constant", 5.0)),
        climb=True,
        max_move=float(job["max_move"]),
        initial=initial,
        periodic=True,
        seed=int(job["seed"]),
        verbose=bool(budget.get("verbose")),
        **_local_options(budget),
    )
    norm = "linf" if str(job.get("norm", "l2")) == "linf" else "l2"
    band.run(
        fmax=float(job["force"]),
        steps=_outer_steps(budget, int(job["cap"])),
        norm=norm,
    )
    point = None
    image = int(band.max_energy_image or 0)
    if band.images and 0 < image < len(band.images) - 1:
        point = np.asarray(band.images[image].get_positions(), dtype=np.float64)
    result = band.result
    outer = getattr(result, "outer_iterations", None)
    if outer is None:
        outer = getattr(result, "n_outer", None)

    class _Local:
        outer_iterations = outer

    return _Local(), int(band.oracle_calls), bool(band.converged), point


def _band_job(job: dict) -> dict:
    _serial()
    _arm_training_cap(job.get("budget"))
    from gpridge import GPNEB
    from gpridge._core import ConvergenceNorm, NEBMode

    box = None if job["box"] is None else np.asarray(job["box"], dtype=np.float64)
    free = np.asarray(job["free"], dtype=bool)
    numbers = np.full(free.size, 78 if job["kind"] == "morse_pt" else 1, dtype=int)
    pbc = box is not None
    counter = HarnessCounter(cache=False, cap=int(job["cap"]))
    state = {"verifying": False}
    calc = BandCalc(job["kind"], box)
    attach_ase_counter(calc, int(job["cap"]), state, counter)
    reactant_xyz = np.asarray(job["reactant"], dtype=np.float64).reshape(-1, 3)
    product_xyz = np.asarray(job["product"], dtype=np.float64).reshape(-1, 3).copy()
    # The library requires frozen coordinates to agree. This problem's frozen
    # atoms differ by a fraction of a picometre, and the library rejects that residue.
    if np.any(~free):
        product_xyz[~free] = reactant_xyz[~free]
    reactant = _atoms(reactant_xyz, free, box, numbers, pbc)
    product = _atoms(product_xyz, free, box, numbers, pbc)
    error = ""
    client = None
    library_converged = False
    point = None
    session = None
    budget = job.get("budget") or {}
    print(
        f"{job['method']} start {job['name']} mode={budget.get('mode')} "
        f"training={budget.get('max_training_points')} wall={budget.get('wall_seconds')}",
        flush=True,
    )
    try:
        _snapshot_calls(calc, counter, job.get("call_snapshot"), job.get("timing_log"))
        if str(budget.get("mode") or "").strip().lower() == "gp_local" and job["method"] != "ci-neb":
            # The session builder's atoms configuration carries no cell, so the
            # pair baseline treats a periodic slab as isolated. The periodic
            # local band sets the cell and the frozen coordinates itself.
            session, client, library_converged, point = _run_local_band(
                reactant, product, calc, job, budget
            )
        else:
            session = GPNEB.from_endpoints(
                reactant,
                product,
                int(job["n_interior"]),
                oracle=calc,
                gp=_gaussian_process(job.get("budget")),
                seed=int(job["seed"]),
                verbose=bool(budget.get("verbose")),
            )
            budget = job.get("budget") or {}
            prepared = session.prepare(
                fmax=float(job["force"]),
                steps=_outer_steps(budget, int(job["cap"])),
                lbfgs_max_move=float(job["max_move"]),
                use_ocineb=job["method"] == "oci-neb",
            )
            if budget:
                _overlay_gp(prepared.gp_params, budget)
                _apply_neb(prepared, budget)
            prepared.gpneb_config.convergence_force_norm = (
                ConvergenceNorm.LINF if str(job.get("norm", "l2")) == "linf" else ConvergenceNorm.L2
            )
            if job["method"] == "ci-neb":
                prepared.gpneb_config.mode = NEBMode.Standard
            session.compute(prepared=prepared, fit_gp=False)
            client = int(session.oracle_calls)
            library_converged = bool(session.converged)
            image = int(session.max_energy_image)
            if 0 < image < len(session.images) - 1:
                point = np.asarray(session.images[image].get_positions(), dtype=np.float64)
    except Exception as exc:
        error = _public_error(exc)
        if not _cap_text(exc):
            point = None
    prefix = ["crash"] if error and "force-call cap" not in error else []
    if point is not None and np.any(~free):
        reactant = np.asarray(job["reactant"], dtype=np.float64).reshape(-1, 3)
        moved = np.linalg.norm(point.reshape(-1, 3)[~free] - reactant[~free], axis=1)
        if moved.size and float(np.max(moved)) > 1e-6:
            prefix.append("fixed_atoms")

    def surface(coords):
        return evaluate_band(job["kind"], np.asarray(coords, dtype=np.float64), box)

    reasons, energy, force, index, _mode = _judge(
        counter,
        surface,
        point,
        free,
        job["force"],
        int(job["cap"]),
        1,
        norm="l2",
        project=bool(np.all(free) and job["kind"] == "lj"),
        prefix=prefix,
    )
    if error and "crash" not in reasons and "force-call cap" not in error:
        reasons = ["crash", *reasons]
    print(
        f"{job['method']} {job['name']} calls={counter.calls} client={client} "
        f"outer={getattr(session, 'outer_iterations', None)} "
        f"success={classify_failure(reasons) is None} failure={classify_failure(reasons)}",
        flush=True,
    )
    return _journal(
        job,
        _record(
            job["name"],
            job["index"],
            counter,
            reasons,
            energy,
            force,
            index,
            1,
            client=client,
            library_converged=library_converged,
            error=error,
        ),
    )


def _dimer_job(job: dict) -> dict:
    _serial()
    _arm_training_cap(job.get("budget"))
    from gpridge import GPDimer
    from gpridge._core import ConvergenceNorm

    positions = np.asarray(job["positions"], dtype=np.float64).reshape(-1, 3)
    free = np.asarray(job["free"], dtype=bool)
    box = None if job["box"] is None else np.asarray(job["box"], dtype=np.float64)
    cell = None if job["cell"] is None else np.asarray(job["cell"], dtype=np.float64)
    numbers = np.asarray(job["numbers"], dtype=int)
    counter = HarnessCounter(cache=False, cap=int(job["cap"]))
    state = {"verifying": False}

    from .surfaces import potential_from_problem

    bound = potential_from_problem(job["problem"])

    def surface(coords):
        energy, gradient = bound(np.asarray(coords, dtype=np.float64), cell)
        return float(energy), np.asarray(gradient, dtype=np.float64)

    calc = FnCalc(surface)
    attach_ase_counter(calc, int(job["cap"]), state, counter)
    _snapshot_calls(calc, counter, job.get("call_snapshot"), job.get("timing_log"))
    atoms = _atoms(positions, free, box if box is not None else cell, numbers, job["pbc"])
    orient = None if job["orient"] is None else np.asarray(job["orient"], dtype=np.float64)
    error = ""
    client = None
    library_converged = False
    point = None
    norm = ConvergenceNorm.LINF if job["norm"] == "linf" else ConvergenceNorm.L2
    budget = job.get("budget") or {}
    print(
        f"gp-dimer start {job['name']} "
        f"training={budget.get('max_training_points')} wall={budget.get('wall_seconds')}",
        flush=True,
    )
    try:
        dimer = GPDimer(
            atoms,
            oracle=calc,
            gp=_gaussian_process(job.get("budget")),
            seed=int(job["seed"]),
            orient=orient,
            convergence_force_norm=norm,
            verbose=False,
        )
        _patch_dimer_budget(job.get("budget") or {})
        if (job.get("budget") or {}).get("model_profile"):
            dimer.model_profile = job["budget"]["model_profile"]
        dimer.run(
            fmax=float(job["force"]),
            steps=_outer_steps(job.get("budget") or {}, int(job["cap"])),
            max_oracle_calls=int(job["cap"]),
        )
        point = np.asarray(dimer.atoms.get_positions(), dtype=np.float64)
        client = int(dimer.oracle_calls)
        library_converged = bool(dimer.converged)
    except Exception as exc:
        error = _public_error(exc)
        if _cap_text(exc):
            point = np.asarray(atoms.get_positions(), dtype=np.float64)
    prefix = ["crash"] if error and "force-call cap" not in error else []
    if point is not None and np.any(~free):
        start = positions.reshape(-1, 3)
        moved = np.linalg.norm(point.reshape(-1, 3)[~free] - start[~free], axis=1)
        if moved.size and float(np.max(moved)) > 1e-6:
            prefix.append("fixed_atoms")
    reasons, energy, force, index, _mode = _judge(
        counter,
        surface,
        point,
        free,
        job["force"],
        int(job["cap"]),
        1,
        norm=job["norm"],
        project=bool(np.all(free) and job["kind"] == "lennard-jones"),
        prefix=prefix,
    )
    print(
        f"gp-dimer {job['name']} calls={counter.calls} client={client} "
        f"success={classify_failure(reasons) is None} failure={classify_failure(reasons)}",
        flush=True,
    )
    return _journal(
        job,
        _record(
            job["name"],
            job["index"],
            counter,
            reasons,
            energy,
            force,
            index,
            1,
            client=client,
            library_converged=library_converged,
            error=error,
        ),
    )


def _cuh2_job(job: dict) -> dict:
    _serial()
    _arm_training_cap(job.get("budget"))
    from gpridge import GPDimer
    from gpridge._core import ConvergenceNorm

    from pypotlib import cpot
    from pypotlib.ase_adapters import PyPotLibCalc

    from .gpridge_dimer import checked_files, starting_atoms, verify_positions

    files = checked_files(Path(job["directory"]), job["hashes"])
    atoms, orientation = starting_atoms(files, job["problem"], float(job["displacement"]))
    counter = HarnessCounter(cache=False, cap=int(job["cap"]))
    state = {"verifying": False}
    calc = PyPotLibCalc(cpot.CuH2Pot())
    attach_ase_counter(calc, int(job["cap"]), state, counter)
    _snapshot_calls(
        calc,
        counter,
        job.get("call_snapshot"),
        job.get("timing_log"),
        skip_when=lambda: bool(state["verifying"]),
    )
    error = ""
    client = None
    library_converged = False
    point = None
    reasons: list[str] = []
    checked: dict = {}
    print(f"cuh2 start {job['name']}", flush=True)
    try:
        dimer = GPDimer(
            atoms,
            oracle=calc,
            gp=_gaussian_process(job.get("budget")),
            seed=int(job["seed"]),
            orient=orientation,
            convergence_force_norm=ConvergenceNorm.LINF,
            verbose=False,
        )
        _patch_dimer_budget(job.get("budget") or {})
        if (job.get("budget") or {}).get("model_profile"):
            dimer.model_profile = job["budget"]["model_profile"]
        dimer.run(
            fmax=float(job["force"]),
            steps=_outer_steps(job.get("budget") or {}, int(job["cap"])),
            max_oracle_calls=int(job["cap"]),
        )
        point = np.asarray(dimer.atoms.get_positions(), dtype=np.float64)
        client = int(dimer.oracle_calls)
        library_converged = bool(dimer.converged)
    except Exception as exc:
        error = _public_error(exc)
        if "force-call cap" not in error:
            reasons.append("crash")
        elif _cap_text(exc):
            point = np.asarray(atoms.get_positions(), dtype=np.float64)
    if "crash" not in reasons and point is not None:
        state["verifying"] = True
        try:
            checked = verify_positions(atoms, point, calc, float(job["force"]))
            reasons.extend(str(reason) for reason in checked["reasons"])
        except Exception as exc:
            error = error or _public_error(exc)
            reasons.append("crash")
        finally:
            state["verifying"] = False
    elif "crash" not in reasons:
        reasons.append("divergence")
    if int(counter.calls) >= int(job["cap"]) and "cap" not in reasons:
        reasons.append("cap")
    print(
        f"cuh2 {job['name']} calls={counter.calls} client={client} "
        f"success={classify_failure(reasons) is None} failure={classify_failure(reasons)}",
        flush=True,
    )
    return _journal(
        job,
        _record(
            job["name"],
            job["index"],
            counter,
            reasons,
            checked.get("energy"),
            checked.get("force_norm"),
            checked.get("hessian_index"),
            1,
            client=client,
            library_converged=library_converged,
            error=error,
        ),
    )


def _index_minimum(kind: str, point: np.ndarray, box, force: float) -> int:
    from .potentials import lennard_jones_hessian, morse_bulk_hessian
    from .stationary import curvature_tolerance, negative_index, vibrational_eigenvalues

    coords = np.asarray(point, dtype=np.float64).reshape(-1)
    if kind == "lj":
        matrix = lennard_jones_hessian(coords)
        values = vibrational_eigenvalues(matrix, coords, rotations=True)
        tolerance = curvature_tolerance(force, float(np.linalg.norm(matrix)))
        return negative_index(values, tolerance)
    matrix = morse_bulk_hessian(coords, box)
    values = np.linalg.eigvalsh(np.asarray(matrix, dtype=np.float64))
    return negative_index(values, _EIGEN_TOL)


def _min_job(job: dict) -> dict:
    _serial()
    _arm_training_cap(job.get("budget"))
    import gpridge

    from .potentials import lennard_jones, morse_bulk

    cap = int(job["cap"])
    counter = HarnessCounter(cache=False, cap=cap)
    box = None if job["box"] is None else np.asarray(job["box"], dtype=np.float64)
    x0 = np.ascontiguousarray(np.asarray(job["coords"], dtype=np.float64).reshape(-1))
    holder = {"x": x0.copy()}

    def bare(flat):
        holder["x"] = np.asarray(flat, dtype=np.float64).reshape(-1).copy()
        if job["kind"] == "lj":
            return lennard_jones(holder["x"])
        return morse_bulk(holder["x"], box)

    error = ""
    client = None
    library_converged = False
    point = None
    budget = job.get("budget") or {}
    print(
        f"gp-min start {job['name']} "
        f"training={budget.get('max_training_points')} wall={budget.get('wall_seconds')}",
        flush=True,
    )
    try:
        result = gpridge.gp_minimize(
            counting_oracle(bare, counter, job.get("call_snapshot"), job.get("timing_log")),
            x0,
            _moving_config(x0),
            _minimize_config(float(job["force"]), cap, int(job["seed"]), job.get("budget") or {}),
        )
        point = np.asarray(result.x_final, dtype=np.float64).reshape(-1)
        client = int(result.oracle_calls)
        library_converged = bool(result.converged)
    except Exception as exc:
        error = _public_error(exc)
        if _cap_text(exc):
            point = holder["x"]
    reasons: list[str] = []
    energy = None
    force = None
    hessian_index = None
    if error and "force-call cap" not in error:
        reasons.append("crash")
    elif point is None or not np.all(np.isfinite(point)):
        reasons.append("divergence")
    else:
        energy, gradient = _charged(counter, bare, point)
        gradient = np.asarray(gradient, dtype=np.float64).reshape(-1)
        force = float(np.linalg.norm(gradient))
        if not np.isfinite(energy) or not np.isfinite(force):
            reasons.append("divergence")
        elif int(counter.calls) >= cap:
            reasons.append("cap")
        elif force > float(job["force"]):
            reasons.append("force_norm")
        else:
            try:
                hessian_index = _index_minimum(job["kind"], point, box, float(job["force"]))
            except Exception as exc:
                error = _public_error(exc)
                reasons.append("crash")
            if "crash" not in reasons and hessian_index != 0:
                reasons.append("hessian_index")
    print(
        f"gp-min {job['name']} calls={counter.calls} client={client} "
        f"success={classify_failure(reasons) is None} failure={classify_failure(reasons)}",
        flush=True,
    )
    return _journal(
        job,
        _record(
            job["name"],
            job["index"],
            counter,
            reasons,
            energy,
            force,
            hessian_index,
            0,
            client=client,
            library_converged=library_converged,
            error=error,
        ),
    )


def _gp_minimize_free(function, x0, force: float, cap: int, seed: int, counter: HarnessCounter, budget: dict | None = None):
    import gpridge

    holder = {"x": np.asarray(x0, dtype=np.float64).reshape(-1).copy()}

    def bare(flat):
        holder["x"] = np.asarray(flat, dtype=np.float64).reshape(-1).copy()
        return function(holder["x"])

    try:
        result = gpridge.gp_minimize(
            counting_oracle(bare, counter),
            holder["x"].copy(),
            _moving_config(holder["x"]),
            _minimize_config(force, cap, seed, budget),
        )
        return np.asarray(result.x_final, dtype=np.float64).reshape(-1), int(result.oracle_calls), bool(result.converged), ""
    except Exception as exc:
        if _cap_text(exc):
            return holder["x"], None, False, _public_error(exc)
        raise


def _extract_cons(root: Path, problem: dict, work: Path) -> list[Path]:
    archive = geometry_archive(root, problem)
    dest = work / "geometries" / problem["id"].replace("/", "-")
    dest.mkdir(parents=True, exist_ok=True)
    marker = dest / ".extracted"
    if not marker.is_file():
        with tarfile.open(archive) as packed:
            packed.extractall(dest, filter="data")
        marker.write_text(archive.name, encoding="utf-8")
    found = sorted(path for path in dest.rglob("*.con") if path.is_file())
    if not found:
        raise FileNotFoundError(f"{problem['id']} archive has no con files")
    return found


def _load_minima(root: Path, problem: dict, work: Path) -> list[tuple[str, np.ndarray, np.ndarray | None]]:
    from .potentials import read_con

    loaded = []
    for path in _extract_cons(root, problem, work):
        pos, box = read_con(path.read_text(encoding="utf-8", errors="replace"))
        loaded.append((path.stem, np.asarray(pos, dtype=np.float64).reshape(-1), None if box is None else np.asarray(box)))
    expected = (problem.get("sample") or {}).get("starts")
    if expected is not None and len(loaded) != int(expected):
        raise ValueError(f"{problem['id']} expected {expected} starts, found {len(loaded)}")
    return loaded


def _ts_jobs(root: Path, problem: dict, template: dict, work: Path, cap: int, force: float) -> list[dict]:
    from .ase_sella import discover, materialize
    from .surfaces import read_con

    material = materialize(root, template, problem, work / "geometry-cache")
    spec = problem.get("potential") or {}
    kind = str(spec.get("kind", "lennard-jones"))
    pbc = tuple(bool(flag) for flag in (spec.get("pbc") or [False, False, False]))
    norm = str((problem.get("convergence") or {}).get("norm", "l2"))
    jobs = []
    for index, (name, paths, _seed) in enumerate(discover(material, {**template, "task": "saddle"})):
        text = paths[0].read_text(encoding="utf-8", errors="replace")
        positions, fixed, cell = read_con(text)
        numbers = np.full(len(positions), 1 if kind == "lennard-jones" else 78, dtype=int)
        jobs.append(
            {
                "name": name,
                "index": index,
                "positions": positions.tolist(),
                "free": (~fixed).tolist(),
                "box": cell.tolist(),
                "cell": cell.tolist(),
                "numbers": numbers.tolist(),
                "pbc": list(pbc),
                "problem": problem,
                "kind": kind,
                "force": force,
                "cap": cap,
                "norm": norm,
                "seed": pair_seed(name, _bootstrap(problem)),
                "orient": None,
            }
        )
    expected = (problem.get("sample") or {}).get("starts")
    if expected is not None and len(jobs) != int(expected):
        raise ValueError(f"{problem['id']} expected {expected} starts, found {len(jobs)}")
    # Build the surface once so later workers find the compiled library.
    from .surfaces import potential_from_problem

    sample = np.asarray(jobs[0]["positions"], dtype=np.float64)
    potential_from_problem(problem)(sample, np.asarray(jobs[0]["cell"], dtype=np.float64))
    return jobs


def _atom_count(job: dict) -> int | None:
    for key in ("reactant", "positions", "coords"):
        raw = job.get(key)
        if raw:
            return len(raw) // 3
    return None


def _geometry_cap(n_atoms: int) -> int:
    """Geometries whose dense covariance stays under about 1 GB.

    Twelve geometries on a 218-atom cell is width ``1 + 3 * 218 = 655``
    and about half a gigabyte. The same row count, scaled by width, is
    the cap. The Pt band templates set no ceiling of their own.
    """
    width = 1 + 3 * int(n_atoms)
    return max(2, (12 * 655) // width)


def _stamp_jobs(jobs: list[dict], template: dict, work: Path) -> list[dict]:
    base = _budget(template)
    journal = str(Path(work) / "journal.jsonl")
    for job in jobs:
        budget = dict(base)
        # gp_local keeps the library window (16 observations). A global
        # geometry cap is a different model and is not in the paper command.
        if "max_training_points" not in budget and str(budget.get("mode") or "") != "gp_local":
            atoms = _atom_count(job)
            if atoms:
                budget["max_training_points"] = _geometry_cap(atoms)
        if "wall_seconds" not in budget:
            if "timeout" in budget:
                budget["wall_seconds"] = int(budget["timeout"])
            elif job.get("reactant") is not None:
                budget["wall_seconds"] = 3600
            else:
                budget["wall_seconds"] = 900
        job["budget"] = budget
        job["journal"] = journal
        job["call_snapshot"] = str(Path(work) / f"{job['name']}.calls")
        job["timing_log"] = str(Path(work) / f"{job['name']}.timing.jsonl")
        if job.get("reactant") is not None:
            job["runner"] = "band"
        elif job.get("coords") is not None:
            job["runner"] = "min"
        elif "displacement" in job:
            job["runner"] = "cuh2"
        else:
            job["runner"] = "dimer"
        job["expected_index"] = 0 if job["runner"] == "min" else 1
    return jobs


def _runners():
    return {
        "band": _band_job,
        "dimer": _dimer_job,
        "cuh2": _cuh2_job,
        "min": _min_job,
    }


def _record_true_calls(counter, snapshot, timing_log, *, since_prev: float, pes_s: float) -> None:
    """Write the measured true-call count and one timing row.

    The count file is replaced in the same directory, so a kill cannot leave
    a partial integer. Surrogate predictions never reach this helper.
    """
    if snapshot:
        path = Path(snapshot)
        temporary = path.with_name(path.name + ".tmp")
        temporary.write_text(f"{int(counter.calls)}\n", encoding="utf-8")
        os.replace(temporary, path)
    if timing_log:
        with open(timing_log, "a", encoding="utf-8") as handle:
            handle.write(
                json.dumps(
                    {
                        "calls": int(counter.calls),
                        "since_prev_s": since_prev,
                        "pes_s": pes_s,
                    }
                )
                + "\n"
            )
            handle.flush()


def _snapshot_calls(calc, counter, snapshot, timing_log, *, skip_when=None) -> None:
    """Write the true potential count each time the oracle calculator runs.

    The search child is killed when the wall elapses, so the parent cannot
    read the counter object. Surrogate predictions do not enter this wrapper.
    ``since_prev_s`` is the time since the previous true evaluation returned,
    which is the surrogate step and its refit. ``skip_when`` leaves a
    verification call out of the snapshot and the timing log.
    """
    import time

    original = calc.calculate
    previous = time.perf_counter()

    def calculate(atoms=None, properties=("energy", "forces"), system_changes=("positions",)):
        nonlocal previous
        if skip_when is not None and skip_when():
            return original(atoms, properties, system_changes)
        started = time.perf_counter()
        since_prev = started - previous
        result = original(atoms, properties, system_changes)
        finished = time.perf_counter()
        previous = finished
        _record_true_calls(
            counter,
            snapshot,
            timing_log,
            since_prev=since_prev,
            pes_s=finished - started,
        )
        return result

    calc.calculate = calculate


def _measured_calls(job: dict):
    path = job.get("call_snapshot")
    if not path:
        return None
    try:
        text = Path(path).read_text(encoding="utf-8").strip()
    except OSError:
        return None
    if not text:
        return None
    try:
        return int(text)
    except ValueError:
        return None


def _wall_record(job: dict, reasons: list[str], error: str, calls=None) -> dict:
    """A start the wall or the child ended.

    ``calls`` is the true potential count written by the child. It is not
    replaced by the problem cap.
    """

    class _Spent:
        calls = 0 if calls is None else int(calls)
        verify_calls = 0

    return _journal(
        job,
        _record(
            job["name"],
            job["index"],
            _Spent(),
            reasons,
            None,
            None,
            None,
            int(job.get("expected_index", 1)),
            client=None,
            library_converged=False,
            error=error,
        ),
    )


def _child_entry(runner: str, job: dict, queue) -> None:
    try:
        queue.put(("ok", _runners()[runner](job)))
    except Exception as exc:
        queue.put(("err", f"{type(exc).__name__}: {exc}"))


def _execute_job(job: dict) -> dict:
    """Run one start, and stop it when its wall elapses.

    A signal does not interrupt a C++ search that has released the GIL.
    The start runs in a child. When the wall elapses the child is killed.
    The recorded count is the true-call snapshot, or zero when that file
    is missing. A failure still costs twice the problem cap in the penalised mean.
    """
    import multiprocessing

    stale = job.get("call_snapshot")
    if stale:
        try:
            Path(stale).unlink()
        except FileNotFoundError:
            pass
    seconds = float((job.get("budget") or {}).get("wall_seconds") or 0)
    runner = str(job.get("runner") or "")
    if seconds <= 0:
        return _runners()[runner](job)
    ctx = multiprocessing.get_context("spawn")
    queue = ctx.Queue()
    proc = ctx.Process(target=_child_entry, args=(runner, job, queue))
    proc.start()
    proc.join(seconds)
    if proc.is_alive():
        proc.terminate()
        proc.join(20)
        if proc.is_alive():
            proc.kill()
            proc.join(10)
        return _wall_record(job, ["cap"], f"wall {int(seconds)}", _measured_calls(job))
    try:
        kind, payload = queue.get(timeout=30)
    except Exception:
        code = proc.exitcode
        return _wall_record(job, ["crash"], f"exit {code}", _measured_calls(job))
    if kind == "err":
        return _wall_record(job, ["crash"], str(payload), _measured_calls(job))
    return payload


def _publish(output, records, template, problem, cap, comment: str, images, parameters, partial: bool) -> dict:
    header = _campaign_comment(template, comment)
    if partial:
        header = "partial true\npartial_reason incomplete\n" + header
    return write_campaign(
        output,
        records,
        template,
        problem,
        {"cap": int(cap)},
        parameters,
        images=images,
        comment=header,
        counter="harness",
    )


def _run_bands(root, problem, template, output, workers, work, limit, method) -> dict:
    from .pes import load_pairs

    settings = band_settings(problem)
    archive = geometry_archive(root, problem)
    pairs = load_pairs(archive, settings["geometry"], settings["pairs"])
    base = _bootstrap(problem)
    jobs = []
    for index, pair in enumerate(pairs):
        jobs.append(
            {
                "name": pair.name,
                "index": index,
                "reactant": np.asarray(pair.reactant).tolist(),
                "product": np.asarray(pair.product).tolist(),
                "free": np.asarray(pair.free).tolist(),
                "box": None if pair.box is None else np.asarray(pair.box).tolist(),
                "kind": settings["potential"],
                "n_interior": settings["n_interior"],
                "max_move": settings["max_move"],
                "force": settings["force_norm"],
                "cap": settings["cap"],
                "norm": str((problem.get("convergence") or {}).get("norm", "l2")),
                "seed": pair_seed(pair.name, base),
                "method": method,
            }
        )
    if limit:
        jobs = jobs[: int(limit)]
    _stamp_jobs(jobs, template, work)
    records = run_jobs(jobs, _execute_job, workers)
    return _publish(
        output,
        records,
        template,
        problem,
        settings["cap"],
        f"method {method}\nbootstrap_seed {base}\n",
        settings["n_interior"],
        _parameters(method, problem, jobs[0]["budget"] if jobs else _budget(template)),
        partial=bool(limit) or len(records) != settings["pairs"],
    )


def _run_dimers(root, problem, template, output, workers, work, limit) -> dict:
    convergence = problem["convergence"]
    cap = int(convergence["max_force_calls"])
    force = float(convergence["force_norm"])
    if problem["id"] == "tsopt/cuh2":
        directory = root / problem["input"]["directory"]
        jobs = []
        for index, displacement in enumerate(problem["sample"]["displacements"]):
            name = f"disp-{displacement}"
            jobs.append(
                {
                    "name": name,
                    "index": index,
                    "displacement": float(displacement),
                    "directory": str(directory),
                    "hashes": problem["input"]["sha256"],
                    "problem": problem,
                    "force": force,
                    "cap": cap,
                    "seed": pair_seed(name, _bootstrap(problem)),
                }
            )
        if limit:
            jobs = jobs[: int(limit)]
        _stamp_jobs(jobs, template, work)
        records = run_jobs(jobs, _execute_job, workers)
        return _publish(
            output,
            records,
            template,
            problem,
            cap,
            f"method gp-dimer\nbootstrap_seed {_bootstrap(problem)}\n",
            None,
            _parameters("gp-dimer", problem, jobs[0]["budget"] if jobs else _budget(template)),
            partial=bool(limit) or len(records) != int(problem["sample"]["starts"]),
        )
    jobs = _ts_jobs(root, problem, template, work, cap, force)
    if limit:
        jobs = jobs[: int(limit)]
    _stamp_jobs(jobs, template, work)
    records = run_jobs(jobs, _execute_job, workers)
    return _publish(
        output,
        records,
        template,
        problem,
        cap,
        f"method gp-dimer\nbootstrap_seed {_bootstrap(problem)}\n",
        None,
        _parameters("gp-dimer", problem, jobs[0]["budget"] if jobs else _budget(template)),
        partial=bool(limit) or len(records) != int(problem["sample"]["starts"]),
    )


def _run_minima(root, problem, template, output, workers, work, limit) -> dict:
    from .runners.rgmin_min import _kind

    convergence = problem["convergence"]
    cap = int(convergence["max_force_calls"])
    force = float(convergence["force_norm"])
    kind = _kind(problem["id"])
    loaded = _load_minima(root, problem, work)
    base = _bootstrap(problem)
    jobs = []
    for index, (name, coords, box) in enumerate(loaded):
        jobs.append(
            {
                "name": name,
                "index": index,
                "coords": coords.tolist(),
                "box": None if kind == "lj" or box is None else box.tolist(),
                "kind": kind,
                "force": force,
                "cap": cap,
                "seed": pair_seed(name, base),
            }
        )
    if limit:
        jobs = jobs[: int(limit)]
    _stamp_jobs(jobs, template, work)
    records = run_jobs(jobs, _execute_job, workers)
    return _publish(
        output,
        records,
        template,
        problem,
        cap,
        f"method gp-min\nbootstrap_seed {base}\n",
        None,
        _parameters("gp-min", problem, jobs[0]["budget"] if jobs else _budget(template)),
        partial=bool(limit) or len(records) != len(loaded),
    )


def _minimum_ok(function, point, free, force: float, counter: HarnessCounter | None = None) -> tuple[bool, float, int]:
    """Force stop and index 0. A search counter records the check as verification."""

    def once(coords):
        if counter is None:
            return function(coords)
        return _charged(counter, function, coords)

    energy, gradient = once(point)
    free_gradient = np.asarray(gradient, dtype=np.float64).reshape(-1, 3)[np.asarray(free, dtype=bool)]
    norm = float(np.linalg.norm(free_gradient))
    coords = np.asarray(point, dtype=np.float64).reshape(-1, 3)
    mask = np.asarray(free, dtype=bool)
    base = coords[mask].reshape(-1)
    hessian = np.empty((base.size, base.size), dtype=np.float64)
    for column in range(base.size):
        plus, minus = base.copy(), base.copy()
        plus[column] += _FD_STEP
        minus[column] -= _FD_STEP
        upper, lower = coords.copy(), coords.copy()
        upper[mask] = plus.reshape(-1, 3)
        lower[mask] = minus.reshape(-1, 3)
        high = np.asarray(once(upper)[1], dtype=np.float64)[mask].reshape(-1)
        low = np.asarray(once(lower)[1], dtype=np.float64)[mask].reshape(-1)
        hessian[:, column] = (high - low) / (2.0 * _FD_STEP)
    hessian = (hessian + hessian.T) / 2.0
    index = vibrational_index(hessian, coords[mask], False)
    return norm <= force and index == 0, float(energy), index


def _run_saddle(root, problem, template, output, work, limit) -> dict:
    _serial()
    from .connection import ProcessTable, connected, periodic_lengths, tolerances
    from .displacement import displace, neighbours
    from .surfaces import load_con, potential_from_problem

    section = template.get("search") or {}
    stop = template.get("stop") or {}
    cap = int(stop["max_force_calls"])
    force = float((problem.get("convergence") or {}).get("force_norm", stop.get("force_norm")))
    goal = int((problem.get("goal") or {}).get("connected_saddles", 27))
    barrier_max = float((problem.get("goal") or {}).get("barrier_below_eV", 1.5))
    listed = [int(part) for part in str(section.get("displace_atoms", "0,1,2,3,4,5,6")).split(",") if part.strip()]
    magnitude = float(section.get("displace_magnitude", 0.1))
    radius = float(section.get("displace_radius", 3.3))
    max_searches = int(section.get("max_searches", 20000))
    offset = float(section.get("endpoint_offset", 0.2))
    paths = (problem.get("input") or {}).get("geometries") or []
    con_path = next(path for path in paths if str(path).endswith(".con"))
    from .ase_sella import _lookup_stored

    positions, fixed, cell = load_con(_lookup_stored(root, con_path))
    free = ~np.asarray(fixed, dtype=bool)
    if any(fixed[atom] for atom in listed):
        raise RuntimeError("a displacement atom is frozen")
    raw = potential_from_problem(problem)
    cell_array = np.asarray(cell, dtype=np.float64)

    def surface(coords):
        return raw(np.asarray(coords, dtype=np.float64).reshape(-1, 3), cell_array)

    def free_surface(flat):
        full = positions.copy()
        full[free] = np.asarray(flat, dtype=np.float64).reshape(-1, 3)
        energy, gradient = surface(full)
        return float(energy), np.asarray(gradient, dtype=np.float64)[free].reshape(-1)

    lengths = periodic_lengths(cell, (problem.get("potential") or {}).get("pbc"))
    distance_difference, energy_difference = tolerances(problem)
    numbers = np.full(len(positions), 78, dtype=int)
    pbc = tuple(bool(flag) for flag in ((problem.get("potential") or {}).get("pbc") or [False, False, False]))
    base = _bootstrap(problem)
    work.mkdir(parents=True, exist_ok=True)
    checkpoint = work / "saddle-checkpoint.json"
    saved = {}
    if checkpoint.is_file():
        saved = json.loads(checkpoint.read_text(encoding="utf-8"))
        if saved.get("template") != template["id"]:
            saved = {}
    if saved:
        minimum = np.asarray(saved["minimum"], dtype=np.float64)
        min_energy = float(saved["min_energy"])
        min_ok = bool(saved["min_ok"])
        minimize_calls = int(saved["minimize_calls"])
        records = list(saved["records"])
        rng = np.random.default_rng()
        rng.bit_generator.state = saved["rng"]
        found = ProcessTable(lengths, distance_difference, energy_difference)
        for saddle, barrier in saved["saddles"]:
            found.add(saddle, barrier)
        searches = int(saved["searches"])
        connected_count = int(saved["connected"])
    else:
        init_counter = HarnessCounter(cache=False, cap=cap)
        minimum, _client, _converged, init_error = _gp_minimize_free(
            free_surface,
            positions[free].reshape(-1),
            force,
            cap,
            pair_seed("initial-min", base),
            init_counter,
            _budget(template),
        )
        minimize_calls = int(init_counter.calls)
        full = positions.copy()
        full[free] = minimum.reshape(-1, 3)
        min_ok, min_energy, _min_index = _minimum_ok(surface, full, free, force)
        if init_error:
            min_ok = False
        rng = np.random.default_rng(_CATALOG_SEED + 1)
        records = []
        found = ProcessTable(lengths, distance_difference, energy_difference)
        searches = 0
        connected_count = 0
    reactant = positions.copy()
    reactant[free] = minimum.reshape(-1, 3)
    near = neighbours(reactant, lengths, radius, listed)
    stop_at = int(limit) if limit else max_searches
    while connected_count < goal and searches < stop_at and searches < max_searches:
        searches += 1
        epicenter, shift, seed = displace(rng, free, listed, near, magnitude)
        del epicenter
        counter = HarnessCounter(cache=False, cap=cap)
        state = {"verifying": False}
        moved = positions.copy()
        moved[free] = (minimum + shift[free].reshape(-1)).reshape(-1, 3)
        calc = FnCalc(surface)
        attach_ase_counter(calc, cap, state, counter)
        atoms = _atoms(moved, free, cell, numbers, pbc)
        error = ""
        client = None
        library_converged = False
        point = None
        try:
            from gpridge import GPDimer
            from gpridge._core import ConvergenceNorm

            dimer = GPDimer(
                atoms,
                oracle=calc,
                gp=_gaussian_process(_budget(template)),
                seed=pair_seed(f"search-{searches}", base),
                orient=np.asarray(seed, dtype=np.float64),
                convergence_force_norm=ConvergenceNorm.L2,
                verbose=False,
            )
            _patch_dimer_budget(_budget(template))
            if _budget(template).get("model_profile"):
                dimer.model_profile = _budget(template)["model_profile"]
            dimer.run(
                fmax=force,
                steps=_outer_steps(_budget(template), cap),
                max_oracle_calls=cap,
            )
            point = np.asarray(dimer.atoms.get_positions(), dtype=np.float64)
            client = int(dimer.oracle_calls)
            library_converged = bool(dimer.converged)
        except Exception as exc:
            error = _public_error(exc)
            if _cap_text(exc):
                point = np.asarray(atoms.get_positions(), dtype=np.float64)
        prefix = ["crash"] if error and "force-call cap" not in error else []
        reasons, energy, force_value, index, mode = _judge(
            counter,
            surface,
            point,
            free,
            force,
            cap,
            1,
            norm="l2",
            project=False,
            prefix=prefix,
        )
        extra = {"barrier": None, "connected_saddle": False}
        if classify_failure(reasons) is None and mode is not None and point is not None and int(counter.calls) < cap:
            direction = np.asarray(mode, dtype=np.float64).reshape(-1)
            scale = float(np.linalg.norm(direction))
            if scale > 0.0:
                direction = direction / scale
            current = np.asarray(point, dtype=np.float64).reshape(-1, 3)[free].reshape(-1)
            ends = []
            bad = False
            for sign, label in ((1.0, "plus"), (-1.0, "minus")):
                try:
                    relaxed, _end_client, _end_ok, end_error = _gp_minimize_free(
                        free_surface,
                        current + sign * offset * direction,
                        force,
                        cap,
                        pair_seed(f"search-{searches}-{label}", base),
                        counter,
                        _budget(template),
                    )
                except Exception as exc:
                    end_error = _public_error(exc)
                    relaxed = current
                    if "force-call cap" not in end_error:
                        reasons.append("crash")
                        bad = True
                        break
                if int(counter.calls) >= cap:
                    reasons.append("cap")
                    bad = True
                    break
                full = positions.copy()
                full[free] = np.asarray(relaxed, dtype=np.float64).reshape(-1, 3)
                ok, _end_energy, _end_index = _minimum_ok(surface, full, free, force, counter)
                if end_error or not ok:
                    reasons.append("bad_minima")
                    bad = True
                    break
                ends.append(full)
            if not bad and len(ends) == 2:
                saddle = np.asarray(point, dtype=np.float64).reshape(-1, 3)
                if not connected(reactant, ends[0], ends[1], lengths, distance_difference):
                    reasons.append("not_connected")
                else:
                    barrier = float(energy) - float(min_energy)
                    extra["barrier"] = barrier
                    if barrier > barrier_max:
                        reasons.append("barrier")
                    elif found.repeat(saddle, barrier):
                        reasons.append("duplicate")
                    else:
                        found.add(saddle, barrier)
                        extra["connected_saddle"] = True
                        connected_count += 1
        name = f"rep1-search{searches}"
        row = _record(
            name,
            searches,
            counter,
            reasons,
            energy,
            force_value,
            index,
            1,
            client=client,
            library_converged=library_converged,
            error=error,
            extra=extra,
        )
        records.append(_journal({"journal": str(work / "journal.jsonl")}, row))
        print(
            f"saddle {name} calls={row['force_calls']} connected={connected_count} "
            f"failure={row['failure']}",
            flush=True,
        )
        checkpoint.write_text(
            json.dumps(
                {
                    "template": template["id"],
                    "minimum": minimum.tolist(),
                    "min_energy": min_energy,
                    "min_ok": min_ok,
                    "minimize_calls": minimize_calls,
                    "rng": rng.bit_generator.state,
                    "records": records,
                    "saddles": [(np.asarray(point).reshape(-1).tolist(), float(barrier)) for point, barrier in found.saddles],
                    "searches": searches,
                    "connected": connected_count,
                },
                default=lambda value: value.item() if isinstance(value, np.generic) else value.tolist(),
            ),
            encoding="utf-8",
        )
    finished = connected_count >= goal or searches >= max_searches
    comment = (
        f"method gp-dimer\nbootstrap_seed {base}\n"
        f"initial_minimization_calls {minimize_calls}\n"
        f"minimum_converged {int(min_ok)}\n"
        f"connected {connected_count}\n"
        f"goal {goal}\n"
        f"cap {cap}\n"
        "cap_basis problem_states_none\n"
    )
    return _publish(
        output,
        records,
        template,
        problem,
        cap,
        comment,
        None,
        {
            **_parameters("gp-dimer", problem, _budget(template)),
            "cap_basis": "The problem states no force-call cap. The template cap is 10000.",
            "initial_minimization_calls": minimize_calls,
            "minimum_converged": bool(min_ok),
            "connected": connected_count,
            "goal": goal,
        },
        partial=not finished,
    )


def run(root, problem_name: str, template_name: str, *, output, workers: int = 1, work=None, limit: int = 0) -> dict:
    """Run one ranked GPRidge template."""
    _serial()
    import gpridge

    if gpridge.__version__ != "1.0.0":
        raise RuntimeError(f"gpridge {gpridge.__version__} is not 1.0.0")
    root = Path(root)
    output = Path(output)
    work = Path(work) if work is not None else output.parent / "work" / Path(output).stem
    work.mkdir(parents=True, exist_ok=True)
    problem = resolve_problem(root, problem_name)
    template = load_template(root, template_name)
    require_pin(template, registry_pin(root, "gpridge"))
    if template.get("problem") and template["problem"] != problem["id"]:
        raise ValueError(f"{template_name} belongs to {template['problem']}")
    method = str((template.get("gpridge") or {}).get("method") or "")
    if method in {"gp-neb", "ci-neb", "oci-neb"}:
        return _run_bands(root, problem, template, output, workers, work, limit, method)
    if method == "gp-dimer":
        if problem["id"] == "saddle-search/pt-island":
            return _run_saddle(root, problem, template, output, work, limit)
        return _run_dimers(root, problem, template, output, workers, work, limit)
    if method == "gp-min":
        return _run_minima(root, problem, template, output, workers, work, limit)
    raise ValueError(f"{template_name} has no gpridge method")
