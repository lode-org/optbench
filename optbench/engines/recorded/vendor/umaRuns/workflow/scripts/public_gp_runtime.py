# SPDX-License-Identifier: MIT
"""Shared pieces for the public GP baseline adapters.

Call counting lives on one box shared by calculator copies. Several of
these codes copy the ASE calculator before they evaluate, and a copied
integer counter would drop those calls.
"""
from __future__ import annotations

import copy
import os
from pathlib import Path


# The statements of CatLearn's force loop that store an array of one element in
# a single element, and the same statements with scalars.
CATLEARN_SCALARS = (
    (
        "pos[i] = pos_flatten[index_force] + self.fs",
        "pos[i] = float(pos_flatten[int(np.ravel(index_force)[0])]) + self.fs",
    ),
    (
        "pos[i] = pos_flatten[index_force] - self.fs",
        "pos[i] = float(pos_flatten[int(np.ravel(index_force)[0])]) - self.fs",
    ),
    (
        "gradients[index_force] = gradients_list[i]",
        "gradients[int(np.ravel(index_force)[0])] = float(np.ravel(gradients_list[i])[0])",
    ),
)


def catlearn_scalar_source(text: str) -> str:
    """Squeeze mask indices and finite-difference values to scalars.

    create_mask uses np.argwhere, so each index is a length-1 array, and the
    GP prediction row is a length-1 array. The force loop stores the same
    number either way. NumPy 2.4 and later refuse the arrays.
    """
    for array, scalar in CATLEARN_SCALARS:
        text = text.replace(array, scalar)
    return text


def ensure_catlearn_scalar_indices(root: Path) -> None:
    """Rewrite the force loop in the CatLearn checkout of a campaign."""
    path = Path(root) / "catlearn" / "optimize" / "mlneb.py"
    if not path.is_file():
        return
    text = path.read_text()
    updated = catlearn_scalar_source(text)
    if updated != text:
        path.write_text(updated)


def patch_catlearn_scalars() -> None:
    """Rewrite the force loop of the imported CatLearn. Its files stay as they are."""
    import inspect

    import catlearn.optimize.mlneb as mlneb

    if getattr(mlneb.ASECalc, "_gpridge_scalars", False):
        return
    lines, start = inspect.getsourcelines(mlneb.ASECalc)
    source = catlearn_scalar_source("\n" * (start - 1) + "".join(lines))
    if any(scalar not in source for _, scalar in CATLEARN_SCALARS):
        raise RuntimeError("the force loop of this CatLearn is not the one of 0.6.2")
    exec(compile(source, mlneb.__file__, "exec"), mlneb.__dict__)
    mlneb.ASECalc._gpridge_scalars = True


def patch_catlearn_neb() -> None:
    """Allow CatLearn's surrogate calculator to serve every band image."""
    import ase.mep.neb as nebmod
    import catlearn.optimize.mlneb as mlneb

    if getattr(mlneb.NEB, "_gpridge_single", False):
        return
    original = nebmod.NEB

    def NEB(images, *args, **kwargs):
        stated = {
            "k": 0.1,
            "climb": False,
            "parallel": False,
            "remove_rotation_and_translation": False,
            "world": None,
            "method": "aseneb",
            "allow_shared_calculator": True,
            "precon": None,
        }
        for name, value in stated.items():
            kwargs.setdefault(name, value)
        return original(images, *args, **kwargs)

    NEB._gpridge_single = True
    mlneb.NEB = NEB


def patch_catlearn_mask() -> None:
    """create_mask returns argwhere columns. The force loop needs integer indices."""
    import numpy as np
    import catlearn.optimize.constraints as constraints
    import catlearn.optimize.mlneb as mlneb

    if getattr(constraints.create_mask, "_gpridge_ravel", False):
        return
    original = constraints.create_mask

    def create_mask(*args, **kwargs):
        return np.ravel(original(*args, **kwargs))

    create_mask._gpridge_ravel = True
    constraints.create_mask = create_mask
    mlneb.create_mask = create_mask


def patch_aidmodel_signature() -> None:
    """GPCalculator passes with_stress; AIDModel.calculate does not accept it."""
    from gpatom.aidmin import AIDModel

    if getattr(AIDModel.calculate, "_gpridge_kwargs", False):
        return
    original = AIDModel.calculate

    def calculate(self, atoms, get_variance=True, **kwargs):
        return original(self, atoms, get_variance=get_variance)

    calculate._gpridge_kwargs = True
    AIDModel.calculate = calculate


def patch_gpatom_calculate() -> None:
    """Accept the with_stress keyword supplied by the ASE caller."""
    from gpatom.gpfp.calculator import GPCalculator

    if getattr(GPCalculator.calculate, "_gpridge_kwargs", False):
        return
    original = GPCalculator.calculate

    def calculate(self, atoms=None, properties=("energy",), system_changes=None, **kwargs):
        return original(self, atoms, properties, system_changes)

    calculate._gpridge_kwargs = True
    GPCalculator.calculate = calculate


def prepare_catlearn_endpoints(start, end, calc) -> None:
    """Store each measured endpoint with its own immutable ASE results."""
    from ase.calculators.singlepoint import SinglePointCalculator

    for atoms in (start, end):
        atoms.calc = copy.copy(calc)
        energy = atoms.get_potential_energy()
        forces = atoms.get_forces(apply_constraint=False)
        atoms.calc = SinglePointCalculator(atoms, energy=energy, forces=forces)


def alias_gpatom_database() -> None:
    """aidmin passes forces to Database.add; the class stores them separately."""
    from gpatom.gpfp.database import Database

    if getattr(Database.add, "_gpridge_forces", False):
        return
    original = Database.add

    def add(self, fingerprint, energy, forces=None):
        original(self, fingerprint, energy)
        if forces is not None:
            self.add_forces(forces)

    add._gpridge_forces = True
    Database.add = add


def alias_scipy_for_gpr() -> None:
    """Preserve sph_harm's order, degree, azimuth and polar-angle arguments.

    sph_harm_y takes degree, order, polar angle and azimuth. Both pairs
    must be exchanged to evaluate the same spherical harmonic.
    """
    import numpy as np
    import scipy.special as special

    if hasattr(special, "sph_harm"):
        return

    def sph_harm(m, n, theta, phi, out=None):
        values = special.sph_harm_y(n, m, phi, theta)
        if out is not None:
            np.copyto(out, values)
            return out
        return values

    special.sph_harm = sph_harm


def alias_ase_for_gpr() -> None:
    """GPR_calculator still imports a stress helper from ase.constraints.

    ASE 3.29 keeps the function in ase.stress. The adapter publishes the
    old name. The conversion itself is unchanged.
    """
    import ase.constraints as constraints

    if hasattr(constraints, "full_3x3_to_voigt_6_stress"):
        return
    from ase.stress import full_3x3_to_voigt_6_stress

    constraints.full_3x3_to_voigt_6_stress = full_3x3_to_voigt_6_stress


def alias_legacy_ase() -> None:
    """Expose ase.mep objects under the module names older GP codes import."""
    import sys

    try:
        import ase.mep.neb as neb
    except ImportError:
        neb = None
    else:
        sys.modules.setdefault("ase.neb", neb)
    try:
        import ase.mep.dimer as dimer
    except ImportError:
        dimer = None
    else:
        sys.modules.setdefault("ase.dimer", dimer)


class _OracleBox:
    def __init__(self) -> None:
        self.n = 0

    def __copy__(self):
        return self

    def __deepcopy__(self, memo):
        return self


def oracle_wrapper(base):
    """Share an oracle and its evaluation count across independent ASE caches."""
    from ase.calculators.calculator import Calculator, all_changes

    class OracleCalculator(Calculator):
        implemented_properties = list(
            getattr(base, "implemented_properties", ["energy", "forces"])
        )

        def __init__(self):
            super().__init__()
            self.base = base
            self.box = _OracleBox()

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            self.results = {}
            before = getattr(self.base, "oracle_calls", None)
            if not isinstance(before, int):
                self.box.n += 1
            try:
                self.base.calculate(atoms, properties, system_changes)
            finally:
                if isinstance(before, int):
                    after = self.base.oracle_calls
                    if after < before:
                        raise RuntimeError("the oracle evaluation counter decreased")
                    self.box.n += after - before
            self.results = copy.deepcopy(self.base.results)

        def __copy__(self):
            other = OracleCalculator.__new__(OracleCalculator)
            Calculator.__init__(other)
            other.base = self.base
            other.box = self.box
            other.results = {}
            if hasattr(self, "oracle_provenance"):
                other.oracle_provenance = copy.deepcopy(self.oracle_provenance)
            return other

        def __deepcopy__(self, memo):
            return self.__copy__()

    return OracleCalculator()


def oracle_calls(calc) -> int | None:
    box = getattr(calc, "box", None)
    if box is None or not hasattr(box, "n"):
        return None
    return int(box.n)


def read_con(path: Path):
    import readcon as rc

    return rc.read_first_frame(str(path)).to_ase()


def bind_charge_spin(atoms, charge: int, spin: int) -> None:
    atoms.info.update({"charge": charge, "spin": spin})
    charges = atoms.get_initial_charges()
    charges[0] = charge
    moments = atoms.get_initial_magnetic_moments()
    moments[0] = spin - 1
    atoms.set_initial_charges(charges)
    atoms.set_initial_magnetic_moments(moments)


def atomic_fmax(atoms) -> float:
    import numpy as np

    forces = atoms.get_forces()
    return float(np.sqrt((forces**2).sum(axis=1)).max())


def validate_images(images, calc, fmax_target: float) -> dict | None:
    """Re-evaluate a path on the oracle. Calls land in the shared box."""
    if not images:
        return None
    before = oracle_calls(calc) or 0
    rows = []
    for index, image in enumerate(images):
        probe = image.copy()
        probe.calc = calc
        energy = float(probe.get_potential_energy())
        fmax = atomic_fmax(probe)
        rows.append({"index": index, "energy_ev": energy, "fmax": fmax})
    crest = max(rows, key=lambda row: row["energy_ev"])
    after = oracle_calls(calc) or 0
    return {
        "n_images": len(rows),
        "crest_index": crest["index"],
        "crest_energy_ev": crest["energy_ev"],
        "crest_fmax": crest["fmax"],
        "meets_fmax": bool(crest["fmax"] <= fmax_target),
        "calls": after - before,
        "fmax_target": fmax_target,
        "images": rows,
    }


def resolve_run_paths(args) -> None:
    """Resolve input and output paths before an optimizer changes directory."""
    for name, value in vars(args).items():
        if isinstance(value, Path):
            setattr(args, name, value.resolve())
    if str(getattr(args, "model", "")).endswith(".pt2"):
        args.model = str(Path(args.model).resolve())


def validate_public_path(rec: dict, images, calc, work: Path, *,
                         optimizer_stopped: bool | None,
                         search_wall_s: float) -> None:
    """Measure a returned band and its crest with the campaign validator.

    The search counter is frozen before path measurements. The native Hessian
    has a separate calculator and contributes its own measured call count.
    """
    import signal
    import time

    rec["search_calls"] = oracle_calls(calc)
    rec["search_wall_s"] = search_wall_s
    rec["optimizer_stop"] = {
        "optimizer": rec["engine"],
        "stopped": optimizer_stopped,
        "force_threshold": rec["fmax"],
        "detail": "The pinned library's force and uncertainty stopping rule.",
    }
    budget = float(rec.get("validation_timeout_s", 540))
    if not 0 < budget < float("inf"):
        raise ValueError("validation timeout must be finite and positive")
    rec["validation_budget_s"] = budget

    def timed_out(_signum, _frame):
        raise TimeoutError("public GP validation wall budget exhausted")

    previous_handler = signal.signal(signal.SIGALRM, timed_out)
    previous_timer = signal.setitimer(signal.ITIMER_REAL, budget)
    started = time.perf_counter()
    try:
        validation = validate_images(images, calc, rec["fmax"])
        rec["validation"] = validation
        rec["converged"] = bool(validation and validation["meets_fmax"])
        if validation is not None:
            remaining = budget - (time.perf_counter() - started)
            if remaining <= 0:
                timed_out(None, None)
            rec["validation_timeout_s"] = remaining
            certify_candidate(rec, images[validation["crest_index"]], work)
    finally:
        signal.setitimer(signal.ITIMER_REAL, *previous_timer)
        signal.signal(signal.SIGALRM, previous_handler)
        measured = oracle_calls(calc)
        search_calls = rec["search_calls"]
        path_calls = (measured - search_calls
                      if measured is not None and search_calls is not None else None)
        saddle_calls = rec.get("validation_calls", 0 if "validation_run" not in rec else None)
        rec["path_validation_calls"] = path_calls
        rec["saddle_validation_calls"] = saddle_calls
        rec["calls_validation"] = (path_calls + saddle_calls
                                   if path_calls is not None and saddle_calls is not None else None)
        rec["total_oracle_calls"] = (measured + saddle_calls
                                     if measured is not None and saddle_calls is not None else None)
        rec["calls"] = rec["total_oracle_calls"]
        rec["validation_wall_s"] = time.perf_counter() - started
        seal_campaign_acceptance(rec)


def package_version(name: str) -> str | None:
    try:
        from importlib.metadata import version
    except ImportError:
        return None
    try:
        return version(name)
    except Exception:
        return None


def slurm_record() -> dict:
    keys = (
        "SLURM_JOB_ID",
        "SLURM_ARRAY_JOB_ID",
        "SLURM_ARRAY_TASK_ID",
        "SLURM_CPUS_PER_TASK",
        "SLURM_JOB_PARTITION",
        "SLURM_MEM_PER_NODE",
    )
    return {key: os.environ[key] for key in keys if os.environ.get(key)}


def torch_threads_from_env() -> None:
    try:
        import torch
    except ImportError:
        return
    raw = os.environ.get("OMP_NUM_THREADS")
    if raw and raw.isdigit():
        torch.set_num_threads(int(raw))


def native_uma_oracle(model: str, task_name: str, *, charge: int, spin: int,
                      engine=None, schema=None):
    """Use the pinned native oracle and one counter shared by calculator copies."""
    import hashlib
    import importlib.util
    import subprocess
    import sys

    source = os.environ.get("GPR_SOURCE_ROOT")
    engine = engine or os.environ.get("GPR_UMA_ENGINE")
    schema = schema or os.environ.get("GPR_UMA_SCHEMA")
    if not source or not engine or not schema:
        raise ValueError("native UMA needs GPR_SOURCE_ROOT, an engine and a schema")
    package = Path(model).resolve(strict=True)
    library = Path(engine).resolve(strict=True)
    schema = Path(schema).resolve(strict=True)
    source = Path(source).resolve(strict=True)
    module_path = (source / "scripts/rgpot_uma_calculator.py").resolve(strict=True)
    import torch

    torch_path = Path(torch.__file__).resolve(strict=True)
    torch_version = str(torch.__version__)
    prefix = os.environ.get("GPR_ORACLE_PYTHON_PREFIX")
    if prefix and not torch_path.is_relative_to(Path(prefix).resolve(strict=True)):
        raise RuntimeError(f"Torch is outside the pinned Python prefix: {torch_path}")
    version = os.environ.get("GPR_ORACLE_TORCH_VERSION")
    if version and torch_version != version:
        raise RuntimeError(f"Torch version {torch_version} differs from pin {version}")
    try:
        revision = subprocess.check_output(
            ["git", "-C", str(source), "rev-parse", "HEAD"],
            text=True, stderr=subprocess.DEVNULL,
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        revision = None
    expected_revision = os.environ.get("GPR_SOURCE_REVISION")
    if expected_revision and revision != expected_revision:
        raise RuntimeError(f"oracle source revision {revision} differs from its pin")
    name = "_gpridge_baseline_native_oracle"
    spec = importlib.util.spec_from_file_location(name, module_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load the native oracle from {module_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    base = module.UmaEngineCalculator(
        package, library, schema, charge=charge, spin=spin, task=task_name,
    )
    calc = oracle_wrapper(base)
    files = {}
    for item in (package, library, schema, module_path):
        with item.open("rb") as stream:
            files[str(item)] = hashlib.file_digest(stream, "sha256").hexdigest()
    calc.oracle_provenance = {
        "backend": "rgpot", "model": str(package), "engine": str(library),
        "schema": str(schema), "source": str(Path(source).resolve()),
        "charge": charge, "spin": spin, "task": task_name,
        "python": sys.version, "python_executable": sys.executable,
        "python_base_prefix": sys.base_prefix,
        "torch": torch_version, "torch_path": str(torch_path),
        "source_revision": revision, "sha256": files,
        "call_counter": "native C ABI evaluations, including failed status",
    }
    return calc


def uma_oracle(model: str, task_name: str, *, charge: int = 0, spin: int = 1,
               engine=None, schema=None):
    """Select the native package oracle or the separately recorded eager oracle."""
    import sys

    if Path(model).suffix == ".pt2" or engine is not None:
        return native_uma_oracle(
            model, task_name, charge=charge, spin=spin, engine=engine, schema=schema,
        )
    os.environ["TORCHDYNAMO_DISABLE"] = "1"
    os.environ["TORCH_COMPILE_DISABLE"] = "1"
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    torch_threads_from_env()
    from uma_baker24_fsm_ric import uma_calculator

    calc = oracle_wrapper(uma_calculator(model, task_name))
    calc.oracle_provenance = {
        "backend": "fairchem", "model": model, "task": task_name,
        "charge": charge, "spin": spin,
    }
    return calc


def copy_shares_box(calc) -> bool:
    """True when copy and deepcopy keep the same call counter. Used by tests."""
    first = oracle_calls(calc)
    cloned = copy.copy(calc)
    deep = copy.deepcopy(calc)
    return cloned.box is calc.box and deep.box is calc.box and oracle_calls(cloned) == first


# Script defaults are the argparse defaults. Launcher rows are the argv those
# scripts pass when their environment overrides are unset. A match is equal
# values, not a claim about which process started the run.
_LIMITS = {
    "dtu_catlearn_mlneb": {
        "defaults": {"wall_s": 2700, "steps": 50, "ml_steps": 250, "n_images": 8},
        "launchers": (
            (
                "launch_public_gp_cell.sh catlearn",
                {"wall_s": 2700, "steps": 400, "ml_steps": 400, "n_images": 8},
            ),
            (
                "launch_mlneb_smoke.sh",
                {"wall_s": 2051, "steps": 400, "ml_steps": 400},
            ),
        ),
        "caps": (
            {
                "name": "steps",
                "role": "outer",
                "meaning": (
                    "Public catlearn.optimize.mlneb.MLNEB.run argument. "
                    "The outer loop breaks when steps <= self.iter. "
                    "That count is surrogate-model iterations, not oracle "
                    "evaluations and not ASE optimizer steps. "
                    "Script default 50."
                ),
            },
            {
                "name": "ml_steps",
                "role": "inner",
                "meaning": (
                    "Inner surrogate MDMin budget. Each pass calls "
                    "neb_opt.run(fmax=fmax*0.85, steps=1). The inner loop "
                    "stops when n_steps_performed > ml_steps-1. That ends "
                    "the inner relaxation, not the outer search. "
                    "Script default 250."
                ),
            },
            {
                "name": "wall_s",
                "role": "wall",
                "meaning": "SIGALRM seconds for the whole run, including validation.",
            },
        ),
    },
    "aenet_gpr": {
        "defaults": {"wall_s": 2700, "ml_steps": 250, "n_images": 8},
        "launchers": (
            (
                "launch_public_gp_cell.sh aenet",
                {"wall_s": 2700, "ml_steps": 250, "n_images": 8},
            ),
            (
                "launch_aenet_gpr_hcn.sh",
                {"wall_s": 2700, "ml_steps": 250, "n_images": 8},
            ),
        ),
        "caps": (
            {
                "name": "ml_steps",
                "role": "inner",
                "meaning": (
                    "Inner surrogate budget passed to AIDNEB.run. "
                    "This adapter sets no outer evaluation cap. "
                    "A normal return is not an evaluation cap. "
                    "Script default 250."
                ),
            },
            {
                "name": "wall_s",
                "role": "wall",
                "meaning": "SIGALRM seconds. This is the outer stop.",
            },
        ),
    },
    "ase_gpatom": {
        "defaults": {"wall_s": 2700, "ml_steps": 250, "n_images": 8},
        "launchers": (
            (
                "launch_public_gp_cell.sh gpatom-neb",
                {"wall_s": 2700, "ml_steps": 250, "n_images": 8},
            ),
            (
                "launch_gpatom_aidneb_hcn.sh",
                {"wall_s": 2700, "ml_steps": 250, "n_images": 8},
            ),
        ),
        "caps": (
            {
                "name": "ml_steps",
                "role": "inner",
                "meaning": (
                    "Inner neb_opt.run budget inside AIDNEB.run. "
                    "This adapter sets no outer evaluation cap. "
                    "Script default 250."
                ),
            },
            {
                "name": "wall_s",
                "role": "wall",
                "meaning": "SIGALRM seconds. This is the outer stop.",
            },
        ),
    },
    "ase_gpatom_aidts": {
        "defaults": {"wall_s": 2700, "steps": 200},
        "launchers": (
            (
                "launch_public_gp_cell.sh gpatom-aidts",
                {"wall_s": 2700, "steps": 200},
            ),
        ),
        "caps": (
            {
                "name": "steps",
                "role": "outer",
                "meaning": (
                    "Outer surrogate iterations. AIDTS stops when "
                    "self.step >= self.steps. Script default 200. "
                    "An exception before that test is not this cap."
                ),
            },
            {
                "name": "wall_s",
                "role": "wall",
                "meaning": "SIGALRM seconds.",
            },
        ),
    },
    "matersim_gpr_calculator": {
        "defaults": {"wall_s": 2051, "steps": 400, "n_images": 8},
        "launchers": (
            (
                "launch_public_gp_cell.sh gpr-calculator",
                {"wall_s": 2700, "steps": 400, "n_images": 8},
            ),
            (
                "launch_gpr_calculator_smoke.sh",
                {"wall_s": 2051, "steps": 400, "n_images": 8},
            ),
        ),
        "caps": (
            {
                "name": "steps",
                "role": "optimizer",
                "meaning": (
                    "ASE optimizer cap passed to neb_calc. The library calls "
                    "opt.run(fmax, steps=steps) and then stores "
                    "nsteps = opt.nsteps + 1. ASE irun stops when "
                    "opt.nsteps reaches steps, so a hit cap is "
                    "nsteps == steps + 1 with library_converged false. "
                    "Script default 400."
                ),
            },
            {
                "name": "wall_s",
                "role": "wall",
                "meaning": (
                    "SIGALRM seconds. Script default 2051. "
                    "The cell launcher passes 2700. "
                    "launch_gpr_calculator_smoke.sh keeps 2051."
                ),
            },
        ),
    },
    "dlfind_gprts": {
        "defaults": {"maxcycle": 400, "maxene": 100000, "wall_s": None},
        "launchers": (
            ("launch_public_gp_cell.sh dlfind-gprts", {"iopt": 101}),
            ("launch_public_gp_cell.sh dlfind-gprmep", {"iopt": 102}),
        ),
        "caps": (
            {
                "name": "maxcycle",
                "role": "optimizer",
                "meaning": (
                    "DL-FIND snapshot default, 400. The 10-line dlf.in "
                    "does not set maxcycle."
                ),
            },
            {
                "name": "maxene",
                "role": "outer",
                "meaning": (
                    "DL-FIND snapshot default energy-evaluation cap, 100000. "
                    "The adapter does not override it."
                ),
            },
            {
                "name": "wall_s",
                "role": "wall",
                "meaning": (
                    "The shell sets no SIGALRM. The cell sbatch wall is "
                    "4 hours and is not an evaluation cap."
                ),
            },
        ),
    },
}

_INSTALL_MARKERS = (
    "InductorError",
    "CppCompileError",
    "features.h",
    "ModuleNotFoundError",
    "No module named",
    "libmopacc",
    "libmopac",
    "Can't open module file",
)


def _is_timeout(error) -> bool:
    if not isinstance(error, str) or not error:
        return False
    return error.startswith("timeout") or "wall budget exhausted" in error


def _is_install(error) -> bool:
    if not isinstance(error, str):
        return False
    return any(marker in error for marker in _INSTALL_MARKERS)


def _meets(rec) -> bool | None:
    validation = rec.get("validation")
    if not isinstance(validation, dict) or "meets_fmax" not in validation:
        return None
    return bool(validation["meets_fmax"])


def _gpr_cap(rec) -> bool | None:
    if rec.get("engine") != "matersim_gpr_calculator":
        return None
    steps = rec.get("steps")
    nsteps = rec.get("nsteps")
    if not isinstance(steps, int) or not isinstance(nsteps, int) or nsteps < 0:
        return None
    return nsteps == steps + 1 and rec.get("library_converged") is False


def _catlearn_cap(rec) -> bool | None:
    if rec.get("engine") != "dtu_catlearn_mlneb":
        return None
    taken = rec.get("acquisition_steps")
    steps = rec.get("steps")
    if not isinstance(taken, int) or not isinstance(steps, int):
        return None
    if rec.get("error"):
        return False
    return taken >= steps and rec.get("library_converged") is not True


def _aidts_cap(rec) -> bool | None:
    if rec.get("engine") != "ase_gpatom_aidts":
        return None
    taken = rec.get("aidts_step")
    steps = rec.get("steps")
    if not isinstance(taken, int) or not isinstance(steps, int):
        return None
    if rec.get("error"):
        return False
    return taken >= steps


def _dlfind_cap(rec) -> bool | None:
    if rec.get("engine") != "dlfind_gprts":
        return None
    if rec.get("native_ok"):
        return False
    hit = False
    known = False
    calls = rec.get("calls")
    cycles = rec.get("cycles")
    if isinstance(calls, int):
        known = True
        hit = hit or calls >= 100000
    if isinstance(cycles, int):
        known = True
        hit = hit or cycles >= 400
    if not known:
        return None
    return hit


def _no_outer_cap(rec) -> bool | None:
    if rec.get("engine") not in ("aenet_gpr", "ase_gpatom"):
        return None
    return False


def _budget_exhausted(rec) -> bool | None:
    flags = [fn(rec) for fn in (_gpr_cap, _catlearn_cap, _aidts_cap, _dlfind_cap, _no_outer_cap)]
    known = [flag for flag in flags if flag is not None]
    if any(known):
        return True
    if known:
        return False
    return None


def _cap_reason(rec) -> str:
    engine = rec.get("engine")
    if engine == "matersim_gpr_calculator":
        return (
            "neb_calc records nsteps = opt.nsteps + 1. "
            f"nsteps {rec.get('nsteps')} with steps {rec.get('steps')} "
            "and library_converged false is the ASE step cap, not an exception."
        )
    if engine == "dtu_catlearn_mlneb":
        return (
            "acquisition_steps reached the public outer iteration cap "
            f"({rec.get('steps')}). ml_steps is only the inner MDMin budget."
        )
    if engine == "ase_gpatom_aidts":
        return (
            "aidts_step reached the outer surrogate cap "
            f"({rec.get('steps')})."
        )
    if engine == "dlfind_gprts":
        return (
            "Energy evaluations reached maxene 100000 or cycles reached "
            "maxcycle 400. Those are the snapshot defaults."
        )
    return "An evaluation cap was exhausted."


def _classify_stop(rec) -> dict:
    error = rec.get("error")
    calls = rec.get("calls")
    meets = _meets(rec)
    library = rec.get("library_converged")
    native = rec.get("native_ok")
    exhausted = _budget_exhausted(rec)
    kind = "optimizer_failure"
    reason = (
        "Stopped without the campaign force cut and without evidence "
        "that an evaluation cap was exhausted."
    )
    if _is_timeout(error):
        kind = "wall"
        reason = "The wall guard fired. This is a wall stop, not an evaluation cap."
    elif error and "traceback" not in rec and calls is None:
        kind = "recorded_error"
        reason = "Recorded without a search. calls stays null. Not an evaluation cap."
    elif error and _is_install(error):
        kind = "preflight"
        reason = (
            "Installation or compiler failure before a finished search. "
            "Not an evaluation cap and not an optimizer result."
        )
    elif error:
        kind = "optimizer_failure"
        reason = "An exception ended the run. An exception is not an evaluation cap."
        if rec.get("engine") == "dtu_catlearn_mlneb":
            reason += (
                " steps is the outer iteration cap and ml_steps is the inner "
                "one-step MDMin cap. The call count does not establish either cap."
            )
    elif exhausted is True:
        kind = "evaluation_cap"
        reason = _cap_reason(rec)
    elif library is True and meets is False:
        kind = "criterion_miss"
        reason = (
            "The library stop test passed and the independent campaign "
            "force cut did not. Not an evaluation cap."
        )
    elif native is True and meets is not True:
        kind = "native_converged"
        reason = (
            "DL-FIND printed Optimisation converged. "
            "The campaign force cut was not met by a clean re-evaluation. "
            "maxcycle 400 and maxene 100000 were not the stop."
        )
        if rec.get("calls_validation") == 0:
            reason += " calls_validation is 0, so the stored fmax is not a clean oracle re-evaluation."
    elif meets is True:
        kind = "converged"
        reason = "The independent campaign force cut was met."
    elif rec.get("engine") == "dlfind_gprts" and native is not True:
        kind = "optimizer_failure"
        if calls is None:
            reason = (
                "find.x did not report Optimisation converged. "
                "The log has no energy-evaluation count, so calls stays null. "
                "maxcycle 400 and maxene 100000 were not established as the stop."
            )
        else:
            reason = (
                f"find.x exited without Optimisation converged after {calls} "
                "energy evaluations. That is below maxene 100000 and is not "
                "an evaluation cap."
            )
    elif library is False:
        kind = "optimizer_failure"
        reason = (
            "The library did not converge and the recorded counter did "
            "not exhaust an evaluation cap."
        )
    elif rec.get("engine") in ("aenet_gpr", "ase_gpatom") and meets is False:
        kind = "optimizer_failure"
        reason = (
            "Returned without the campaign force cut. "
            "ml_steps is the inner surrogate budget. "
            "This adapter has no outer evaluation cap."
        )
    return {
        "kind": kind,
        "budget_exhausted": exhausted,
        "reason": reason,
    }


def seal_campaign_acceptance(rec: dict) -> None:
    """Campaign acceptance is ``native_saddle_accepted`` on a native report.

    The pinned Baker and Birkholz manifests both set
    ``force_norm`` to ``max_force_on_atom``. Cartesian L2 is only the
    Birkholz default when a manifest omits ``force_norm``. A crest
    maximum-force check is not this decision. The optimizer's own stop
    stays in ``optimizer_stop``. Without a ``validate_native_saddle``
    report, ``accepted`` stays null. That measurement is not invented.
    """
    from eon_acceptance import decide, effective_force_norm, paper_settings

    panel = rec.get("panel")
    if panel not in ("baker", "birkholz"):
        rec["accepted"] = None
        rec["acceptance_skipped"] = "panel is not baker or birkholz"
        rec["ok"] = False
        return
    settings = paper_settings(panel)
    rec["acceptance_settings"] = {
        "force_norm": effective_force_norm(panel, settings),
        "force_tolerance": settings["force_tolerance"],
        "reference_energy_rule": settings["reference_energy_rule"],
        "manifest": {
            "baker": "native_baker_paper_c555918f7.json",
            "birkholz": "native_birkholz_paper_c555918f7.json",
        }[panel],
    }
    report = rec.get("native_validation")
    if not isinstance(report, dict) or "n_imaginary" not in report:
        rec["accepted"] = None
        rec.setdefault(
            "acceptance_skipped",
            "validate_native_saddle was not run; a maximum-atomic-force check is not acceptance",
        )
        rec["ok"] = False
        return
    stopped = ((rec.get("optimizer_stop") or {}).get("stopped") is True
               and not rec.get("error"))
    accepted, _native = decide(panel, settings, report, stopped)
    rec["accepted"] = bool(accepted)
    rec["ok"] = bool(accepted)


def certify_candidate(rec: dict, atoms, work: Path) -> None:
    """Run ``validate_native_saddle`` when the native archive library is configured.

    ``GPR_NATIVE_BUILD`` must contain ``lib/libreadcon_db.so``.
    ``GPR_UMA_ENGINE`` is the engine shared library. The package path is
    ``GPR_UMA_PACKAGE`` or the record's model. The saddle file keeps the
    atoms' cell. This calls the native stencil and its adaptive weak-mode
    refinement. It does not call the unrefined baseline validator.
    """
    build = os.environ.get("GPR_NATIVE_BUILD")
    engine = os.environ.get("GPR_UMA_ENGINE")
    if not build or not engine:
        rec["acceptance_skipped"] = (
            "validate_native_saddle was not run "
            "(GPR_NATIVE_BUILD and GPR_UMA_ENGINE unset). "
            "A maximum-atomic-force check is not acceptance."
        )
        return
    import readcon as rc

    from eon_acceptance import measure_native_saddle

    certificate = Path(work) / "certificate"
    certificate.mkdir(parents=True, exist_ok=True)
    geometry = atoms.copy()
    geometry.set_array("forces", None)
    rc.write_con(str(certificate / "pos.con"),
                 [rc.ConFrame.from_ase(geometry)], precision=17)
    model = os.environ.get("GPR_UMA_PACKAGE", rec.get("model"))
    timeout = float(rec.get("validation_timeout_s", 540))
    if not 0 < timeout < float("inf"):
        raise ValueError("validation timeout must be finite and positive")
    rec["validation_timeout_s"] = timeout
    try:
        report, note = measure_native_saddle(
            certificate,
            rec,
            build,
            {"potential": "uma"},
            {
                "charge": int(rec.get("charge", 0)),
                "spin": int(rec.get("spin", 1)),
                "task": rec.get("task_name") or "omol",
            },
            model,
            engine,
            timeout,
        )
    except Exception as exc:
        report, note = None, "validate_native_saddle failed: %s" % exc
    rec["validation_measurement"] = note
    if report is None:
        rec["acceptance_skipped"] = note
        return
    rec["native_validation"] = report


def apply_run_accounting(rec: dict) -> None:
    """Record effective caps and why the run stopped.

    Does not change calls, ok, converged, or error. An exception is not
    relabelled as a cap. A cap is not relabelled as an optimizer failure.
    """
    engine = rec.get("engine")
    profile = _LIMITS.get(engine)
    if profile is None:
        return
    defaults = dict(profile["defaults"])
    if engine == "dlfind_gprts":
        effective = {
            "maxcycle": 400,
            "maxene": 100000,
            "wall_s": None,
            "iopt": rec.get("iopt"),
        }
    else:
        effective = {key: rec[key] for key in defaults if key in rec}
    overridden = [key for key, value in defaults.items() if key in effective and effective[key] != value]
    matches = []
    for name, wanted in profile["launchers"]:
        if wanted and all(effective.get(key) == value for key, value in wanted.items()):
            matches.append(name)
    caps = []
    for spec in profile["caps"]:
        row = dict(spec)
        row["value"] = effective.get(spec["name"])
        caps.append(row)
    limits = {
        "script_defaults": defaults,
        "effective": effective,
        "overridden_from_script_defaults": overridden,
        "argv_matches": matches,
        "argv_match_note": (
            "Equal effective values. Not a process-parent proof."
        ),
        "caps": caps,
    }
    if engine == "dtu_catlearn_mlneb":
        limits["pinned_adapter_not_applied"] = (
            "baseline-source run_catlearn_cell.py at "
            "8a69e8696a5338c23aacc97594c5eb4fdfee6594 imports "
            "catlearn.activelearning.mlneb and treats --steps "
            "(default 500) as an oracle-evaluation cap, with "
            "--ml-steps 1000, --n-images 15 and --wall-s 2400. "
            "The public SUNCAT pin has no such module. That file was not applied."
        )
    rec["limits"] = limits
    rec["stop"] = _classify_stop(rec)
