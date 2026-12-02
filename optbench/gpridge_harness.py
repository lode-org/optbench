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


def counting_oracle(evaluate, counter: HarnessCounter):
    """One harness charge for each ``gp_minimize`` oracle entry.

    The refused call at the cap is not counted. The returned gradient is
    ``dE/dx``.
    """

    def oracle(x):
        flat = np.ascontiguousarray(np.asarray(x, dtype=np.float64).reshape(-1))
        try:
            counter.charge((float(counter.calls + counter.verify_calls),))
        except ForceCallCap as exc:
            raise RuntimeError("force-call cap") from exc
        energy, gradient = evaluate(flat)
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


def _budget(template: dict) -> dict:
    """Training knobs present on the template. An empty dict leaves the library defaults."""
    block = template.get("gpridge") or {}
    budget: dict = {}
    for key in (
        "gp_train_iter",
        "max_training_points",
        "hp_max_iter",
        "num_iter",
        "num_bigiter",
        "report_level",
    ):
        if block.get(key) is not None:
            budget[key] = int(block[key])
    if block.get("actdist_fro") is not None:
        budget["actdist_fro"] = float(block["actdist_fro"])
    if block.get("library_build"):
        budget["library_build"] = str(block["library_build"])
    return budget


def _gaussian_process(budget: dict | None):
    """A process whose trailing refit uses the same caps as the search.

    The dimer driver refits this process after the search, from its own
    parameter dict. That dict is separate from the search parameters.
    """
    from gpridge import GaussianProcess
    from gpridge._api import default_gpr_parameters

    params = default_gpr_parameters()
    budget = budget or {}
    if "hp_max_iter" in budget:
        params["max_iter"] = int(budget["hp_max_iter"])
    if "report_level" in budget:
        params["report_level"] = int(budget["report_level"])
    if "actdist_fro" in budget:
        params["actdist_fro"] = float(budget["actdist_fro"])
    return GaussianProcess(gpr_params=params)


def _overlay_gp(params: dict, budget: dict) -> None:
    """Copy the hyperparameter refit cap onto a GP parameter dict.

    ``max_iter`` is that cap (``preset_parameters("fast")`` sets 100).
    ``num_iter`` and ``num_bigiter`` belong to the geometry search and stay
    at the values the driver writes from the problem.
    """
    if "hp_max_iter" in budget:
        params["max_iter"] = int(budget["hp_max_iter"])
    if "report_level" in budget:
        params["report_level"] = int(budget["report_level"])
    if "actdist_fro" in budget:
        params["actdist_fro"] = float(budget["actdist_fro"])


def _patch_dimer_budget(budget: dict) -> None:
    """Apply the refit cap inside the parameter dict the dimer driver builds.

    ``GPDimer.run`` copies ``default_parameters`` and ``canonical_dimer_parameters``
    and then sets ``T_dimer`` from ``fmax`` and ``num_bigiter`` from ``steps``.
    The caller passes the problem force and the problem call cap as those two
    arguments. Patching the builders is what reaches the refit ``max_iter``.
    """
    if not any(key in budget for key in ("hp_max_iter", "report_level", "actdist_fro")):
        return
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
    """Outer geometry iterations. The problem call cap is the limit.

    ``GPDimer.run`` stores ``steps`` in ``num_bigiter``. ``GPNEBSession.prepare``
    stores ``steps`` in ``GPNEBConfig.max_outer_iter``. A fast-preset
    ``num_bigiter`` is a geometry budget and is not read here. ``budget`` is
    accepted so callers keep one signature.
    """
    del budget
    return int(cap)


class _RecentRows:
    """Keep the newest training geometries.

    ``GPRCalculator`` drops the oldest stored geometry once the history is
    longer than ``max_training_points``. Dimer and band searches expose the
    same decision as ``retain_training_rows``.
    """

    def __init__(self, max_size: int):
        self.max_size = int(max_size)

    def retain_training_rows(self, rows):
        count = len(rows)
        if count <= self.max_size:
            return list(range(count))
        start = count - self.max_size
        return list(range(start, count))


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
        return _RecentRows(size)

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
    if "max_training_points" in budget:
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


def _band_job(job: dict) -> dict:
    _serial()
    from gpridge import GPNEB
    from gpridge._core import ConvergenceNorm, NEBMode

    _arm_training_cap(job.get("budget"))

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
    print(f"{job['method']} start {job['name']}", flush=True)
    try:
        session = GPNEB.from_endpoints(
            reactant,
            product,
            int(job["n_interior"]),
            oracle=calc,
            gp=_gaussian_process(job.get("budget")),
            seed=int(job["seed"]),
            verbose=False,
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
    from gpridge import GPDimer
    from gpridge._core import ConvergenceNorm

    _arm_training_cap(job.get("budget"))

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
    atoms = _atoms(positions, free, box if box is not None else cell, numbers, job["pbc"])
    orient = None if job["orient"] is None else np.asarray(job["orient"], dtype=np.float64)
    error = ""
    client = None
    library_converged = False
    point = None
    norm = ConvergenceNorm.LINF if job["norm"] == "linf" else ConvergenceNorm.L2
    print(f"gp-dimer start {job['name']}", flush=True)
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
    from gpridge import GPDimer
    from gpridge._core import ConvergenceNorm

    _arm_training_cap(job.get("budget"))
    from pypotlib import cpot
    from pypotlib.ase_adapters import PyPotLibCalc

    from .gpridge_dimer import checked_files, starting_atoms, verify_positions

    files = checked_files(Path(job["directory"]), job["hashes"])
    atoms, orientation = starting_atoms(files, job["problem"], float(job["displacement"]))
    counter = HarnessCounter(cache=False, cap=int(job["cap"]))
    state = {"verifying": False}
    calc = PyPotLibCalc(cpot.CuH2Pot())
    attach_ase_counter(calc, int(job["cap"]), state, counter)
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
    print(f"gp-min start {job['name']}", flush=True)
    try:
        result = gpridge.gp_minimize(
            counting_oracle(bare, counter),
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


def _stamp_jobs(jobs: list[dict], template: dict, work: Path) -> list[dict]:
    budget = _budget(template)
    journal = str(Path(work) / "journal.jsonl")
    for job in jobs:
        job["budget"] = budget
        job["journal"] = journal
    return jobs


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
    records = run_jobs(jobs, _band_job, workers)
    return _publish(
        output,
        records,
        template,
        problem,
        settings["cap"],
        f"method {method}\nbootstrap_seed {base}\n",
        settings["n_interior"],
        _parameters(method, problem, _budget(template)),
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
        records = run_jobs(jobs, _cuh2_job, workers)
        return _publish(
            output,
            records,
            template,
            problem,
            cap,
            f"method gp-dimer\nbootstrap_seed {_bootstrap(problem)}\n",
            None,
            _parameters("gp-dimer", problem, _budget(template)),
            partial=bool(limit) or len(records) != int(problem["sample"]["starts"]),
        )
    jobs = _ts_jobs(root, problem, template, work, cap, force)
    if limit:
        jobs = jobs[: int(limit)]
    _stamp_jobs(jobs, template, work)
    records = run_jobs(jobs, _dimer_job, workers)
    return _publish(
        output,
        records,
        template,
        problem,
        cap,
        f"method gp-dimer\nbootstrap_seed {_bootstrap(problem)}\n",
        None,
        _parameters("gp-dimer", problem, _budget(template)),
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
    records = run_jobs(jobs, _min_job, workers)
    return _publish(
        output,
        records,
        template,
        problem,
        cap,
        f"method gp-min\nbootstrap_seed {base}\n",
        None,
        _parameters("gp-min", problem, _budget(template)),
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
    _arm_training_cap(_budget(template))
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
