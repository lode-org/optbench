#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["ase>=3.23", "numpy", "pyyaml", "sella"]
# ///
"""Hermes 500 head-to-head: gpridge, Sella, the ASE dimer and the eOn dimer.

One cell is one geometry, one arm and one seed. The seed is the initial
minimum-mode displacement drawn by ``seeded_displacement`` (the same
generator the Baker dimer replicates use). Sella receives that vector as
its initial eigenmode (``v0``). Acceptance is the campaign bar: maximum
atomic force below the configured cut (0.0514221 eV/Å, the 0.0514 eV/Å
board tolerance) and an index-1 saddle. The Hessian is a central
difference of 0.01 Å with rigid motion projected out; a mode is
unresolved when its frequency lies within 50 cm^-1 of zero. Search calls
and the index check are counted apart. Each run is one thread and stops
at the wall cap.

The production calculator is the UMA oracle the Baker and Birkholz boards
use (``baseline_oracle.make_oracle``). ``gfn2-xtb`` evaluates GFN2-xTB
through the libxtb that ships with the eOn client, which is the molecular
backend that client already links, so the Python arms and the eOn dimer
share one surface when the traced UMA package is not in the checkout.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from math import sqrt
from pathlib import Path

import numpy as np
from ase.calculators.calculator import Calculator, all_changes

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

FMAX = 0.0514221
WALL_S = 600
DISPLACEMENT = 0.01
FREQUENCY_TOLERANCE = 50.0
ARMS = ("gpridge", "sella", "ase_dimer", "eon_dimer")


def pin_one_thread() -> None:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"


def systems(root: Path) -> list[dict]:
    """Geometry records under ``root/{singlets,doublets}/*.xyz``."""
    found = []
    for folder, uhf, prefix in (("singlets", 0, "singlet"), ("doublets", 1, "doublet")):
        directory = root / folder
        if not directory.is_dir():
            continue
        for path in sorted(directory.glob("*.xyz")):
            found.append({
                "label": f"{prefix}_{path.stem}",
                "xyz": path,
                "uhf": uhf,
                "charge": 0,
                "spin": uhf + 1,
            })
    return found


def system_by_label(root: Path, label: str) -> dict:
    for record in systems(root):
        if record["label"] == label:
            return record
    raise KeyError(label)


def seed_mode(shape, seed: int) -> np.ndarray:
    from uma_baker24_fsm_ric import seeded_displacement

    return seeded_displacement(shape, seed)


def max_force(atoms) -> float:
    forces = atoms.get_forces()
    return float(np.linalg.norm(forces, axis=1).max())


def rigid_basis(atoms) -> np.ndarray:
    """Orthonormal mass-weighted translations and rotations."""
    masses = atoms.get_masses()
    sqrtm = np.sqrt(masses)
    center = np.average(atoms.get_positions(), axis=0, weights=masses)
    relative = atoms.get_positions() - center
    columns = []
    for axis in range(3):
        vector = np.zeros((len(atoms), 3))
        vector[:, axis] = sqrtm
        columns.append(vector.ravel())
    for axis in range(3):
        direction = np.zeros(3)
        direction[axis] = 1.0
        columns.append((np.cross(relative, direction) * sqrtm[:, None]).ravel())
    matrix = np.column_stack(columns)
    q, r = np.linalg.qr(matrix)
    scale = np.max(np.abs(np.diag(r)))
    keep = np.abs(np.diag(r)) > 1e-8 * max(scale, 1.0)
    return q[:, keep]


def cartesian_hessian(atoms, step: float = DISPLACEMENT) -> tuple[np.ndarray, int]:
    """Central-difference Cartesian Hessian, and the force calls it spent."""
    origin = atoms.get_positions().copy()
    count = len(atoms) * 3
    hessian = np.zeros((count, count))
    calls = 0
    for index in range(count):
        trial = origin.reshape(-1).copy()
        trial[index] += step
        atoms.set_positions(trial.reshape(len(atoms), 3))
        plus = atoms.get_forces().reshape(-1)
        calls += 1
        trial[index] -= 2 * step
        atoms.set_positions(trial.reshape(len(atoms), 3))
        minus = atoms.get_forces().reshape(-1)
        calls += 1
        hessian[:, index] = -(plus - minus) / (2 * step)
    atoms.set_positions(origin)
    return 0.5 * (hessian + hessian.T), calls


def frequencies_cm(atoms, hessian: np.ndarray) -> np.ndarray:
    """Vibrational frequencies in cm^-1 after removing rigid motion."""
    from ase import units

    masses = atoms.get_masses()
    weights = np.repeat(masses ** -0.5, 3)
    weighted = weights[:, None] * hessian * weights[None, :]
    rigid = rigid_basis(atoms)
    projector = np.eye(weighted.shape[0]) - rigid @ rigid.T
    values, vectors = np.linalg.eigh(projector)
    complement = vectors[:, values > 0.5]
    curvature = np.linalg.eigvalsh(complement.T @ weighted @ complement)
    scale = units._hbar * units.m / sqrt(units._e * units._amu) / units.invcm
    frequencies = np.empty(curvature.shape[0])
    for index, lam in enumerate(curvature):
        magnitude = scale * sqrt(abs(float(lam)))
        frequencies[index] = magnitude if lam >= 0 else -magnitude
    return frequencies


def index_report(atoms, fmax: float) -> dict:
    """Index-1 check. ``atoms`` must already carry the campaign calculator."""
    force = max_force(atoms)
    hessian, calls = cartesian_hessian(atoms)
    frequencies = frequencies_cm(atoms, hessian)
    imaginary = int(np.sum(frequencies < -FREQUENCY_TOLERANCE))
    unresolved = int(np.sum(np.abs(frequencies) <= FREQUENCY_TOLERANCE))
    first_order = imaginary == 1 and unresolved == 0
    return {
        "fmax_eV_A": force,
        "validation_calls": calls,
        "n_imaginary": imaginary,
        "n_unresolved": unresolved,
        "index1": first_order,
        "val_accepted": bool(first_order and force < fmax),
    }


class Gfn2Calculator(Calculator):
    """GFN2-xTB through the libxtb the eOn client is linked against."""

    implemented_properties = ["energy", "forces"]

    def __init__(self, library: str, charge: float = 0.0, uhf: int = 0):
        import ctypes

        Calculator.__init__(self)
        self.n_calls = 0
        self._ctypes = ctypes
        self._lib = ctypes.CDLL(library)
        self._charge = float(charge)
        self._uhf = int(uhf)
        self._ready = False
        self._bind()

    def _bind(self) -> None:
        ctypes = self._ctypes
        lib = self._lib
        env_p = ctypes.c_void_p
        lib.xtb_newEnvironment.restype = env_p
        lib.xtb_newMolecule.restype = env_p
        lib.xtb_newCalculator.restype = env_p
        lib.xtb_newResults.restype = env_p
        lib.xtb_newMolecule.argtypes = [
            env_p, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
            ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_bool),
        ]
        lib.xtb_updateMolecule.argtypes = [
            env_p, env_p, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ]
        lib.xtb_loadGFN2xTB.argtypes = [env_p, env_p, env_p, ctypes.c_char_p]
        lib.xtb_setVerbosity.argtypes = [env_p, ctypes.c_int]
        lib.xtb_singlepoint.argtypes = [env_p, env_p, env_p, env_p]
        lib.xtb_getEnergy.argtypes = [env_p, env_p, ctypes.POINTER(ctypes.c_double)]
        lib.xtb_getGradient.argtypes = [env_p, env_p, ctypes.POINTER(ctypes.c_double)]
        lib.xtb_checkEnvironment.restype = ctypes.c_int
        lib.xtb_checkEnvironment.argtypes = [env_p]
        lib.xtb_getError.argtypes = [env_p, ctypes.c_char_p, ctypes.POINTER(ctypes.c_int)]
        self._env = lib.xtb_newEnvironment()
        lib.xtb_setVerbosity(self._env, 0)

    def _error(self) -> str:
        ctypes = self._ctypes
        size = ctypes.c_int(512)
        buffer = ctypes.create_string_buffer(512)
        self._lib.xtb_getError(self._env, buffer, ctypes.byref(size))
        return buffer.value.decode(errors="replace") or "xtb failed"

    def calculate(self, atoms=None, properties=("energy", "forces"), system_changes=all_changes):
        from ase.units import Bohr, Hartree

        Calculator.calculate(self, atoms, properties, system_changes)
        atoms = self.atoms
        ctypes = self._ctypes
        positions = np.ascontiguousarray(atoms.get_positions() / Bohr, dtype=np.float64)
        count = len(atoms)
        if not self._ready:
            numbers = (ctypes.c_int * count)(*atoms.get_atomic_numbers().tolist())
            coords = (ctypes.c_double * (count * 3))(*positions.ravel())
            charge = ctypes.c_double(self._charge)
            uhf = ctypes.c_int(self._uhf)
            lattice = (ctypes.c_double * 9)(*([0.0] * 9))
            periodic = (ctypes.c_bool * 3)(False, False, False)
            self._mol = self._lib.xtb_newMolecule(
                self._env, ctypes.c_int(count), numbers, coords, ctypes.byref(charge),
                ctypes.byref(uhf), lattice, periodic)
            self._calc = self._lib.xtb_newCalculator()
            self._res = self._lib.xtb_newResults()
            self._lib.xtb_loadGFN2xTB(self._env, self._mol, self._calc, None)
            if self._lib.xtb_checkEnvironment(self._env) != 0:
                raise RuntimeError(self._error())
            self._lattice = lattice
            self._ready = True
            self._count = count
        if count != self._count:
            raise ValueError("xtb calculator was built for a different atom count")
        coords = (ctypes.c_double * (count * 3))(*positions.ravel())
        self._lib.xtb_updateMolecule(self._env, self._mol, coords, self._lattice)
        self._lib.xtb_singlepoint(self._env, self._mol, self._calc, self._res)
        self.n_calls += 1
        if self._lib.xtb_checkEnvironment(self._env) != 0:
            raise RuntimeError(self._error())
        energy = ctypes.c_double()
        self._lib.xtb_getEnergy(self._env, self._res, ctypes.byref(energy))
        gradient = (ctypes.c_double * (count * 3))()
        self._lib.xtb_getGradient(self._env, self._res, gradient)
        forces = -np.array(gradient, dtype=float).reshape(count, 3) * (Hartree / Bohr)
        self.results = {"energy": float(energy.value * Hartree), "forces": forces}


def resolve_xtb(library: str, eonclient: str) -> str:
    if library:
        return library
    resolved = shutil.which(eonclient) or eonclient
    sibling = Path(resolved).resolve().parent.parent / "lib" / "libxtb.so"
    if sibling.is_file():
        return str(sibling)
    import ctypes.util

    found = ctypes.util.find_library("xtb")
    if found:
        return found
    raise FileNotFoundError("libxtb was not found beside eonclient or on the loader path")


def make_calculator(kind: str, charge: int, spin: int, model: str, task: str,
                    threads: int, library: str, eonclient: str):
    if kind == "uma":
        from baseline_oracle import make_oracle

        return make_oracle(model, task, charge, spin, threads=threads)
    if kind == "gfn2-xtb":
        return Gfn2Calculator(resolve_xtb(library, eonclient), charge=charge, uhf=spin - 1)
    raise ValueError(f"unknown calculator kind {kind}")


def _counting(base):
    from uma_baker24_fsm_ric import counting_calculator

    counter = counting_calculator(base)
    # The xtb calculator counts on itself; the wrapper counts too.
    return counter


def _finish(record, atoms, base, fmax: float, search_calls: int) -> dict:
    atoms.calc = base
    force = max_force(atoms)
    record["calls"] = int(search_calls)
    record["fmax_eV_A"] = force
    record["converged"] = bool(force < fmax)
    if not record["converged"]:
        record["accepted"] = False
        record["ok"] = False
        record["validation_calls"] = 0
        record["failure_mode"] = f"force {force:.4f} above {fmax}"
        return record
    report = index_report(atoms, fmax)
    record.update(report)
    record["accepted"] = bool(report["val_accepted"])
    record["ok"] = record["accepted"]
    if record["accepted"]:
        record["failure_mode"] = ""
    else:
        record["failure_mode"] = (
            f"index {report['n_imaginary']} imaginary, {report['n_unresolved']} unresolved"
        )
    return record


def run_sella(atoms, base, mode, work: Path, fmax: float, steps: int, threads: int) -> dict:
    from sella import Sella
    from explicit_options import accepted

    # Sella's internal v0 has length 3N-6, not a Cartesian mode. The seed
    # shifts the published guess by 0.05 Å along that shared mode so the
    # six replicates differ, and the optimizer stays the campaign one
    # (order 1, internal coordinates).
    direction = mode / (float(np.linalg.norm(mode)) or 1.0)
    atoms.set_positions(atoms.get_positions() + 0.05 * direction)
    counter = _counting(base)
    atoms.calc = counter
    before = counter.n_calls
    opt = Sella(atoms, **accepted(
        Sella,
        logfile=str(work / "sella.log"),
        restart=None,
        trajectory=None,
        master=None,
        delta0=0.1,
        sigma_inc=1.15,
        sigma_dec=0.65,
        rho_dec=5.0,
        rho_inc=1.035,
        order=1,
        eig=True,
        eta=0.0001,
        method="prfo",
        gamma=0.1,
        threepoint=False,
        constraints=None,
        constraints_tol=1e-05,
        v0=None,
        internal=True,
        append_trajectory=False,
        rs="mis",
        nsteps_per_diag=3,
        diag_every_n=None,
        hessian_progress=False,
        hessian_function=None,
        optimize_cell=False,
        cell_mask=None,
        exp_cell_factor=None,
        scalar_pressure=0.0,
        smax=None,
        allow_fragments=False,
        niggli=False,
        refine_initial_hessian=False,
        save_hessian=None,
        exact_geodesic=True,
        max_cpu_threads=threads,
        hessian_delta=0.0001,
    ))
    opt.run(fmax=fmax, steps=steps)
    return {"search_calls": counter.n_calls - before, "steps": int(getattr(opt, "nsteps", 0))}


def run_ase_dimer(atoms, base, mode, work: Path, fmax: float, steps: int) -> dict:
    from ase.mep.dimer import DimerControl, MinModeAtoms, MinModeTranslate
    from ase.parallel import world

    counter = _counting(base)
    atoms.calc = counter
    before = counter.n_calls
    control = DimerControl(
        logfile=str(work / "dimer.log"),
        eigenmode_logfile=None,
        comm=world,
        eigenmode_method="dimer",
        f_rot_min=0.1,
        f_rot_max=1.00,
        max_num_rot=1,
        trial_angle=3.141592653589793 / 4.0,
        trial_trans_step=0.001,
        maximum_translation=0.1,
        cg_translation=True,
        use_central_forces=True,
        dimer_separation=0.0001,
        initial_eigenmode_method="displacement",
        extrapolate_forces=False,
        displacement_method="vector",
        gauss_std=0.1,
        order=1,
        mask=None,
        displacement_center=None,
        displacement_radius=None,
        number_of_displacement_atoms=None,
    )
    dimer = MinModeAtoms(atoms, control, eigenmodes=None, random_seed=None, comm=world)
    dimer.displace(
        displacement_vector=mode, mask=None, method=None,
        displacement_center=None, radius=None, number_of_atoms=None,
        gauss_std=None, mic=True, log=True,
    )
    opt = MinModeTranslate(dimer, logfile=str(work / "dimer_opt.log"), trajectory=None)
    opt.run(fmax=fmax, steps=steps)
    atoms.set_positions(dimer.atoms.get_positions())
    return {"search_calls": counter.n_calls - before, "steps": int(getattr(opt, "nsteps", 0))}


def _eon_results(path: Path) -> dict:
    out = {}
    if not path.is_file():
        return out
    for line in path.read_text(errors="replace").splitlines():
        parts = line.split()
        if len(parts) < 2:
            continue
        key = parts[-1]
        out[key] = line[:line.rfind(key)].strip()
    return out


def eon_order(atoms) -> np.ndarray:
    """Original atom indices in the order ASE writes an eOn ``.con`` file."""
    order = []
    for indices in atoms.symbols.indices().values():
        order.extend(int(index) for index in indices)
    return np.asarray(order, dtype=int)


def eon_box(calculator: str) -> float:
    """Cubic cell written into ``pos.con``.

    The rgpot UMA engine reads that cell; the campaign packages are traced
    in a 25 Å box. Molecular GFN2-xTB is nonperiodic, and a finite box makes
    its SCF treat the molecule as a crystal.
    """
    if calculator == "uma":
        return 25.0
    if calculator == "gfn2-xtb":
        return 0.0
    raise ValueError(f"eOn has no adapter for calculator {calculator}")


def uma_engine(configured: str) -> str:
    """``libuma_engine.so``, the same resolution as ``run_eon_cell.py``.

    An explicit path wins. Otherwise ``EON_ENGINE``, then
    ``GPR_NATIVE_BUILD`` plus the packaged UmaPot library.
    """
    if configured:
        path = Path(configured)
        if not path.is_file():
            raise FileNotFoundError("configured eOn UMA engine is missing")
        return str(path)
    named = os.environ.get("EON_ENGINE", "")
    if named and Path(named).is_file():
        return named
    build = os.environ.get("GPR_NATIVE_BUILD", "")
    if build:
        path = Path(build) / "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so"
        if path.is_file():
            return str(path)
    raise FileNotFoundError("EON_ENGINE or GPR_NATIVE_BUILD is required")


_FINAL_COORDS = re.compile(
    r"Final midpoint coordinates \(\d+ atoms\):\s*\n(.*?)End of final midpoint coordinates",
    re.S,
)


def apply_gprd_geometry(atoms, text: str) -> None:
    """Replace ``atoms`` with the saddle gprd printed, in the original order.

    The log lists coordinates in the ``.con`` species order. Scoring the
    untouched guess would accept or reject the published start.
    """
    match = _FINAL_COORDS.search(text)
    if not match:
        raise ValueError("gprd does not report final coordinates")
    rows = [line for line in match.group(1).strip().splitlines() if line.strip()]
    coords = np.array([[float(value) for value in line.split()] for line in rows])
    order = eon_order(atoms)
    if len(coords) != len(atoms) or coords.shape[1] != 3:
        raise ValueError("gprd final coordinate count does not match the geometry")
    restored = np.empty_like(atoms.positions)
    restored[order] = coords
    atoms.set_positions(restored)


def gprd_schema_path(configured: str) -> Path:
    """Cap'n Proto schema that encodes ``finalConvergenceForce``."""
    if configured:
        path = Path(configured)
        if not path.is_file():
            raise FileNotFoundError("configured gprd params schema is missing")
        return path
    source = os.environ.get("GPR_NATIVE_SOURCE", "")
    if source:
        path = Path(source) / "schema" / "gprd_params.capnp"
        if path.is_file():
            return path
    raise FileNotFoundError(
        "gprd params schema missing; the force cut is finalConvergenceForce in params.bin"
    )


def write_gprd_params(work: Path, fmax: float, schema: str) -> Path:
    """Campaign dimer blob with this cell's maximum-atomic-force cut."""
    import tomllib

    toml_path = HERE.parents[1] / "params" / "birkholz_dimer.toml"
    parameters = tomllib.loads(toml_path.read_text())
    parameters["problem"]["finalConvergenceForce"] = float(fmax)
    parameters["problem"]["convergenceForceNorm"] = "maxForceOnAtom"
    parameters["cellDimensions"] = [25.0, 0.0, 0.0, 0.0, 25.0, 0.0, 0.0, 0.0, 25.0]
    schema_path = gprd_schema_path(schema)
    sys.path.insert(0, str(schema_path.parents[1] / "scripts"))
    from prepare_petmad_assets import populate_message_from_toml
    import capnp

    message = populate_message_from_toml(parameters, capnp.load(str(schema_path)))
    blob = work / "params.bin"
    with blob.open("wb") as stream:
        message.write(stream)
    return blob


def run_eon(atoms, mode, work: Path, fmax: float, steps: int, seed: int,
            eonclient: str, charge: int, uhf: int, wall_s: int, calculator: str,
            model: str, task: str, engine: str) -> dict:
    from ase.io import read, write

    client = shutil.which(eonclient) or eonclient
    if not Path(client).is_file() and shutil.which(client) is None:
        raise FileNotFoundError(f"eonclient not on PATH ({eonclient})")
    eon = work / "eon"
    eon.mkdir(parents=True, exist_ok=True)
    frame = atoms.copy()
    frame.set_pbc(False)
    box = eon_box(calculator)
    frame.set_cell([box, box, box])
    write(eon / "pos.con", frame, format="eon")
    order = eon_order(atoms)
    file_mode = mode[order]
    norm = float(np.linalg.norm(file_mode))
    direction = file_mode / norm if norm > 0 else file_mode
    (eon / "direction.dat").write_text(
        "\n".join(" ".join(f"{value:.17g}" for value in row) for row in direction) + "\n"
    )
    if calculator == "gfn2-xtb":
        potential = [
            "[Potential]",
            "potential = xtb",
            "",
            "[XTBPot]",
            f"charge = {charge}",
            f"uhf = {uhf}",
            "paramset = GFN2xTB",
            "",
        ]
    elif calculator == "uma":
        engine = uma_engine(engine)
        potential = [
            "[Potential]",
            "potential = rgpot",
            "",
            "[RgpotPot]",
            "backend = uma",
            f"model_path = {model}",
            f"task_name = {task}",
            f"charge = {charge}",
            f"multiplicity = {uhf + 1}",
            f"engine_path = {engine}",
            "",
        ]
    else:
        raise ValueError(f"eOn has no adapter for calculator {calculator}")
    (eon / "config.ini").write_text(
        "\n".join([
            "[Main]",
            "job = saddle_search",
            f"random_seed = {seed}",
            "parallel = false",
            "",
            *potential,
            "[Optimizer]",
            "opt_method = lbfgs",
            f"max_iterations = {steps}",
            f"converged_force = {fmax}",
            "convergence_metric = max_atom",
            "",
            "[Saddle Search]",
            "min_mode_method = dimer",
            "client_displace_type = load",
            f"displace_magnitude = {norm:.17g}",
            f"converged_force = {fmax}",
            "",
            "[Dimer]",
            "improved = true",
            "opt_method = cg",
            "",
        ])
    )
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"
    proc = subprocess.run(
        [client], cwd=eon, env=env, capture_output=True, text=True,
        errors="replace", timeout=wall_s,
    )
    (eon / "eonclient.out").write_text(proc.stdout or "")
    (eon / "eonclient.err").write_text(proc.stderr or "")
    results = _eon_results(eon / "results.dat")
    saddle = eon / "saddle.con"
    calls = results.get("total_force_calls")
    record = {
        "eon_returncode": proc.returncode,
        "eon_termination_reason": results.get("termination_reason"),
        "eon_termination_reason_text": results.get("termination_reason_text"),
        "search_calls": int(float(calls)) if calls is not None else None,
    }
    if not saddle.is_file():
        tail = (proc.stderr or proc.stdout or "").strip().splitlines()
        reason = tail[-1][:200] if tail else results.get("termination_reason_text") or "no saddle"
        raise RuntimeError(reason)
    loaded = read(saddle, format="eon")
    restored = np.empty_like(atoms.positions)
    restored[order] = loaded.get_positions()
    atoms.set_positions(restored)
    return record


def run_gpridge(atoms, mode, work: Path, driver: str, kind: str, model: str,
                task: str, charge: int, spin: int, wall_s: int, fmax: float,
                schema: str) -> dict:
    """gprd, the gpridge dimer, with the campaign's UMA flags when that is the oracle."""
    binary = shutil.which(driver) or driver
    if shutil.which(driver) is None and not Path(driver).is_file():
        raise FileNotFoundError(f"gprd not on PATH ({driver})")
    if kind != "uma":
        raise RuntimeError(
            f"gprd is invoked on the UMA oracle; this cell's calculator is {kind}"
        )
    from ase.io import write

    frame = atoms.copy()
    frame.set_cell([25.0, 25.0, 25.0])
    frame.set_pbc(False)
    write(work / "pos.con", frame, format="eon")
    file_mode = mode[eon_order(atoms)]
    (work / "direction.dat").write_text(
        "\n".join(" ".join(f"{value:.17g}" for value in row) for row in file_mode) + "\n"
    )
    params = write_gprd_params(work, fmax, schema)
    command = [
        binary, "--pos", str(work / "pos.con"), "--orient", str(work / "direction.dat"),
        "--config", str(params),
        "--potential", "uma", "--model", model, "--task-name", task,
        "--uma-charge", str(charge), "--uma-spin", str(spin),
        "--uncertainty-mode", "map", "--hyperparameter-mode", "scg",
        "--gp-model-profile", "gprd_zbl", "--gp-zbl-prior-mean", "true",
        "--convergence-force-norm", "max_force_on_atom",
    ]
    (work / "argv.txt").write_text(" ".join(command) + "\n")
    proc = subprocess.run(
        command, cwd=work, capture_output=True, text=True, errors="replace",
        timeout=wall_s, env=dict(os.environ, OMP_NUM_THREADS="1"),
    )
    (work / "gprd.out").write_text(proc.stdout or "")
    (work / "gprd.err").write_text(proc.stderr or "")
    text = (proc.stdout or "") + "\n" + (proc.stderr or "")
    if proc.returncode not in (0, 2):
        tail = text.strip().splitlines()
        raise RuntimeError(tail[-1][:200] if tail else f"gprd exit {proc.returncode}")
    apply_gprd_geometry(atoms, text)
    match = re.search(r"Oracle calls(?: \(dimer total\))?:\s*(\d+)", text)
    calls = int(match.group(1)) if match else None
    return {"search_calls": calls, "gprd_returncode": proc.returncode}


def run_cell(spec: dict) -> dict:
    """Run one (arm, geometry, seed) and return the result record."""
    pin_one_thread()
    from ase.io import read, write

    arm = spec["arm"]
    seed = int(spec["seed"])
    fmax = float(spec["fmax"])
    wall_s = int(spec["wall_s"])
    work = Path(spec["work"])
    work.mkdir(parents=True, exist_ok=True)
    atoms = read(spec["xyz"])
    atoms.info.update({"charge": spec["charge"], "spin": spec["spin"]})
    mode = seed_mode(atoms.positions.shape, seed)
    record = {
        "arm": arm,
        "label": spec["label"],
        "seed": seed,
        "calculator": spec["calculator"],
        "fmax_tol_eV_A": fmax,
        "oracle_threads": 1,
        "wall_s": None,
        "ok": False,
        "accepted": False,
        "failure_mode": "",
    }
    started = time.monotonic()

    def timed_out(_signum, _frame):
        raise TimeoutError(f"wall cap {wall_s}s")

    signal.signal(signal.SIGALRM, timed_out)
    signal.alarm(wall_s)
    try:
        if arm == "eon_dimer":
            detail = run_eon(
                atoms, mode, work, fmax, int(spec["eon_steps"]), seed,
                spec["eonclient"], int(spec["charge"]), int(spec["spin"]) - 1, wall_s,
                spec["calculator"], spec.get("model", ""), spec.get("task", "omol"),
                spec.get("eon_engine", ""),
            )
            search_calls = detail.pop("search_calls")
            record.update(detail)
            base = make_calculator(
                spec["calculator"], spec["charge"], spec["spin"], spec.get("model", ""),
                spec.get("task", "omol"), 1, spec.get("xtb_library", ""), spec["eonclient"],
            )
            atoms.calc = base
            if search_calls is None:
                raise RuntimeError("eOn wrote a saddle without a force-call count")
            _finish(record, atoms, base, fmax, search_calls)
        elif arm == "gpridge":
            detail = run_gpridge(
                atoms, mode, work, spec["gprd"], spec["calculator"],
                spec.get("model", ""), spec.get("task", "omol"),
                int(spec["charge"]), int(spec["spin"]), wall_s, fmax,
                spec.get("gprd_schema", ""),
            )
            search_calls = detail.pop("search_calls")
            record.update(detail)
            if search_calls is None:
                raise RuntimeError("gprd exited without an oracle-call count")
            base = make_calculator(
                spec["calculator"], spec["charge"], spec["spin"], spec.get("model", ""),
                spec.get("task", "omol"), 1, spec.get("xtb_library", ""), spec.get("eonclient", "eonclient"),
            )
            atoms.calc = base
            _finish(record, atoms, base, fmax, search_calls)
        else:
            base = make_calculator(
                spec["calculator"], spec["charge"], spec["spin"], spec.get("model", ""),
                spec.get("task", "omol"), 1, spec.get("xtb_library", ""), spec.get("eonclient", "eonclient"),
            )
            if arm == "sella":
                detail = run_sella(atoms, base, mode, work, fmax, int(spec["sella_steps"]), 1)
            elif arm == "ase_dimer":
                detail = run_ase_dimer(atoms, base, mode, work, fmax, int(spec["dimer_steps"]))
            else:
                raise ValueError(f"unknown arm {arm}")
            search_calls = detail.pop("search_calls")
            record.update(detail)
            atoms.calc = base
            _finish(record, atoms, base, fmax, search_calls)
        write(work / "saddle.xyz", atoms)
    except TimeoutError:
        record["failure_mode"] = "timeout"
        record["ok"] = False
        record["accepted"] = False
    except Exception as exc:
        record["failure_mode"] = f"{type(exc).__name__}: {exc}"
        record["ok"] = False
        record["accepted"] = False
    finally:
        signal.alarm(0)
        record["wall_s"] = round(time.monotonic() - started, 3)
        out = Path(spec["out"])
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    return record


def campaign_specs(config: dict, repo: Path) -> list[dict]:
    block = config["hermes_h2h"]
    root = repo / block.get("geom_dir", "data/hermes500")
    chosen = set(block.get("labels") or [])
    rows = []
    calc = block["calculator"]
    for system in systems(root):
        if chosen and system["label"] not in chosen:
            continue
        for seed in block["seeds"]:
            for arm in block["arms"]:
                work = repo / block["results"] / "cells" / arm / system["label"] / f"s{seed}"
                rows.append({
                    "arm": arm,
                    "label": system["label"],
                    "seed": int(seed),
                    "xyz": str(system["xyz"]),
                    "charge": system["charge"],
                    "spin": system["spin"],
                    "calculator": calc["kind"],
                    "model": calc.get("model", "uma-s-1p1"),
                    "task": calc.get("task", "omol"),
                    "xtb_library": calc.get("xtb_library", ""),
                    "fmax": float(block.get("fmax", FMAX)),
                    "wall_s": int(block.get("wall_s", WALL_S)),
                    "sella_steps": int(block.get("sella_steps", 2000)),
                    "dimer_steps": int(block.get("dimer_steps", 500)),
                    "eon_steps": int(block.get("eon_steps", 1000)),
                    "eonclient": block.get("eonclient", "eonclient"),
                    "eon_engine": block.get("eon_engine", ""),
                    "gprd": block.get("gprd", "gprd"),
                    "gprd_schema": block.get("gprd_schema", ""),
                    "work": str(work),
                    "out": str(work / "result.json"),
                })
    return rows


def summarise(records: list[dict]) -> dict:
    arms = {}
    for arm in ARMS:
        rows = [row for row in records if row["arm"] == arm]
        accepted = [row for row in rows if row.get("accepted")]
        calls = [row["calls"] for row in accepted if isinstance(row.get("calls"), int)]
        walls = [row["wall_s"] for row in rows if isinstance(row.get("wall_s"), (int, float))]
        arms[arm] = {
            "n": len(rows),
            "accepted": len(accepted),
            "success_rate": (len(accepted) / len(rows)) if rows else None,
            "median_force_calls_accepted": float(np.median(calls)) if calls else None,
            "median_wall_s": float(np.median(walls)) if walls else None,
        }
    losses = []
    labels = sorted({row["label"] for row in records})
    for label in labels:
        mine = [row for row in records if row["label"] == label and row["arm"] == "gpridge"]
        if not mine:
            continue
        mine_ok = sum(1 for row in mine if row.get("accepted"))
        others = {}
        for arm in ARMS:
            if arm == "gpridge":
                continue
            rows = [row for row in records if row["label"] == label and row["arm"] == arm]
            others[arm] = sum(1 for row in rows if row.get("accepted"))
        best = max(others.values()) if others else 0
        if mine_ok < len(mine) or mine_ok < best:
            modes = sorted({row.get("failure_mode") or "accepted" for row in mine})
            losses.append({
                "label": label,
                "gpridge_accepted": mine_ok,
                "seeds": len(mine),
                "other_accepted": others,
                "failure_modes": [mode for mode in modes if mode],
            })
    return {"arms": arms, "gpridge_losses": losses}


def _print_summary(summary: dict) -> None:
    print(f"{'arm':<12} {'success':>10} {'n':>6} {'median calls':>14} {'median wall s':>14}")
    for arm, row in summary["arms"].items():
        rate = row["success_rate"]
        rate_s = f"{rate:.3f}" if rate is not None else "-"
        calls = row["median_force_calls_accepted"]
        calls_s = f"{calls:.1f}" if calls is not None else "-"
        wall = row["median_wall_s"]
        wall_s = f"{wall:.2f}" if wall is not None else "-"
        print(f"{arm:<12} {rate_s:>10} {row['n']:>6} {calls_s:>14} {wall_s:>14}")
    print("gpridge losses:")
    if not summary["gpridge_losses"]:
        print("  (none)")
    for loss in summary["gpridge_losses"]:
        print(
            f"  {loss['label']}: {loss['gpridge_accepted']}/{loss['seeds']} "
            f"others={loss['other_accepted']} modes={loss['failure_modes']}"
        )


def self_check() -> None:
    """Index of a constructed saddle, and a missing gprd still writes a record."""
    from ase import Atoms

    atoms = Atoms("C3", positions=[[0.0, 0.0, 0.0], [1.2, 0.0, 0.0], [0.3, 1.1, 0.1]], masses=[1, 1, 1])
    origin = atoms.get_positions().copy()
    rigid = rigid_basis(atoms)
    count = rigid.shape[0]
    values, vectors = np.linalg.eigh(np.eye(count) - rigid @ rigid.T)
    complement = vectors[:, values > 0.5]
    curvatures = np.array([-0.05, 0.2, 0.4])
    assert complement.shape[1] == 3
    hessian = complement @ np.diag(curvatures) @ complement.T

    class Quadratic:
        n_calls = 0
        results = {}

        def get_forces_on(self, positions):
            self.n_calls += 1
            displacement = (positions - origin).reshape(-1)
            return (-hessian @ displacement).reshape(-1, 3)

    holder = Quadratic()

    class Wrapped(Atoms):
        pass

    probe = atoms.copy()

    def forces():
        return holder.get_forces_on(probe.get_positions())

    probe.calc = type("C", (), {"get_forces": lambda self: forces(), "results": {}})()
    # index_report calls atoms.get_forces(), which uses atoms.calc.
    from ase.calculators.calculator import Calculator, all_changes

    class Quad(Calculator):
        implemented_properties = ["energy", "forces"]

        def calculate(self, atoms=None, properties=("forces",), system_changes=all_changes):
            Calculator.calculate(self, atoms, properties, system_changes)
            displacement = (self.atoms.get_positions() - origin).reshape(-1)
            self.results = {
                "energy": 0.5 * float(displacement @ hessian @ displacement),
                "forces": (-hessian @ displacement).reshape(-1, 3),
            }

    probe.calc = Quad()
    report = index_report(probe, FMAX)
    assert report["n_imaginary"] == 1, report
    assert report["n_unresolved"] == 0, report
    assert report["index1"] and report["val_accepted"], report
    mode_a = seed_mode((4, 3), 1)
    mode_b = seed_mode((4, 3), 1)
    mode_c = seed_mode((4, 3), 2)
    assert np.allclose(mode_a, mode_b) and not np.allclose(mode_a, mode_c)
    import tempfile
    from ase.io import read as ase_read
    from ase.io import write

    order = eon_order(atoms)
    con = Path(tempfile.gettempdir()) / "hermes-h2h-order.con"
    write(con, atoms, format="eon")
    grouped = ase_read(con, format="eon")
    restored = np.empty_like(atoms.positions)
    restored[order] = grouped.positions
    assert np.allclose(restored, atoms.positions)
    assert eon_box("uma") == 25.0 and eon_box("gfn2-xtb") == 0.0
    saved = {key: os.environ.pop(key, None) for key in ("EON_ENGINE", "GPR_NATIVE_BUILD")}
    try:
        try:
            uma_engine("")
        except FileNotFoundError as exc:
            assert "EON_ENGINE or GPR_NATIVE_BUILD" in str(exc)
        else:
            raise AssertionError("a missing UMA engine must be refused")
    finally:
        for key, value in saved.items():
            if value is not None:
                os.environ[key] = value
    mixed = Atoms("HCH", positions=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    order = eon_order(mixed)
    assert list(order) == [0, 2, 1]
    target = np.array([[0.2, 0.0, 0.0], [1.3, 0.0, 0.0], [0.0, 1.4, 0.0]])
    filed = "\n".join(" ".join(f"{value:.8f}" for value in row) for row in target[order])
    log = f"Final midpoint coordinates (3 atoms):\n{filed}\nEnd of final midpoint coordinates\n"
    apply_gprd_geometry(mixed, log)
    assert np.allclose(mixed.positions, target)

    with tempfile.TemporaryDirectory() as tmp:
        xyz = Path(tmp) / "a.xyz"
        write(xyz, atoms)
        spec = {
            "arm": "gpridge", "label": "singlet_000", "seed": 0, "xyz": str(xyz),
            "charge": 0, "spin": 1, "calculator": "gfn2-xtb", "model": "", "task": "omol",
            "xtb_library": "", "fmax": FMAX, "wall_s": 30, "sella_steps": 5,
            "dimer_steps": 5, "eon_steps": 5, "eonclient": "eonclient",
            "gprd": "/nonexistent/gprd", "work": str(Path(tmp) / "cell"),
            "out": str(Path(tmp) / "cell" / "result.json"),
        }
        record = run_cell(spec)
        assert record["accepted"] is False
        assert "gprd not on PATH" in record["failure_mode"]
        assert Path(spec["out"]).is_file()
    print("hermes h2h self-check passed")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)

    run = sub.add_parser("run")
    run.add_argument("--spec", type=Path)
    run.add_argument("--arm")
    run.add_argument("--label")
    run.add_argument("--seed", type=int)
    run.add_argument("--xyz")
    run.add_argument("--out")
    run.add_argument("--work")
    run.add_argument("--calculator", default="uma")
    run.add_argument("--model", default="uma-s-1p1")
    run.add_argument("--task", default="omol")
    run.add_argument("--charge", type=int, default=0)
    run.add_argument("--spin", type=int, default=1)
    run.add_argument("--fmax", type=float, default=FMAX)
    run.add_argument("--wall-s", type=int, default=WALL_S)
    run.add_argument("--sella-steps", type=int, default=2000)
    run.add_argument("--dimer-steps", type=int, default=500)
    run.add_argument("--eon-steps", type=int, default=1000)
    run.add_argument("--eonclient", default="eonclient")
    run.add_argument("--eon-engine", default="")
    run.add_argument("--gprd", default="gprd")
    run.add_argument("--xtb-library", default="")

    smoke = sub.add_parser("smoke")
    smoke.add_argument("--config", type=Path, required=True)
    smoke.add_argument("--jobs", type=int, default=1)

    table = sub.add_parser("table")
    table.add_argument("--root", type=Path, required=True)
    table.add_argument("--out", type=Path, required=True)

    sub.add_parser("self-check")
    args = parser.parse_args(argv)
    if args.cmd == "self-check":
        self_check()
        return 0
    if args.cmd == "run":
        if args.spec:
            spec = json.loads(args.spec.read_text())
        else:
            missing = [name for name in ("arm", "label", "seed", "xyz", "out") if getattr(args, name) is None]
            if missing:
                raise SystemExit(f"run needs --spec or {missing}")
            spec = {
                "arm": args.arm, "label": args.label, "seed": args.seed, "xyz": args.xyz,
                "out": args.out, "work": args.work or str(Path(args.out).parent),
                "calculator": args.calculator, "model": args.model, "task": args.task,
                "charge": args.charge, "spin": args.spin, "fmax": args.fmax,
                "wall_s": args.wall_s, "sella_steps": args.sella_steps,
                "dimer_steps": args.dimer_steps, "eon_steps": args.eon_steps,
                "eonclient": args.eonclient, "eon_engine": args.eon_engine,
                "gprd": args.gprd, "gprd_schema": "", "xtb_library": args.xtb_library,
            }
        run_cell(spec)
        return 0
    if args.cmd == "table":
        records = [json.loads(path.read_text()) for path in sorted(args.root.rglob("result.json"))]
        summary = summarise(records)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(summary, indent=2) + "\n")
        _print_summary(summary)
        return 0
    import yaml

    config = yaml.safe_load(args.config.read_text())
    repo = HERE.parents[2]
    specs = campaign_specs(config, repo)
    if not specs:
        raise SystemExit(f"no Hermes geometries under {repo / 'data' / 'hermes500'}; run scripts/fetch_hermes500.py")
    records = []
    if args.jobs <= 1:
        for spec in specs:
            records.append(run_cell(spec))
            print(f"{spec['arm']} {spec['label']} s{spec['seed']} {records[-1]['failure_mode'] or 'accepted'}", flush=True)
    else:
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor, as_completed

        context = mp.get_context("spawn")
        with ProcessPoolExecutor(max_workers=args.jobs, mp_context=context) as pool:
            futures = {pool.submit(run_cell, spec): spec for spec in specs}
            for future in as_completed(futures):
                spec = futures[future]
                record = future.result()
                records.append(record)
                print(
                    f"{spec['arm']} {spec['label']} s{spec['seed']} {record['failure_mode'] or 'accepted'}",
                    flush=True,
                )
    summary = summarise(records)
    out = repo / config["hermes_h2h"]["results"] / "summary.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, indent=2) + "\n")
    _print_summary(summary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
