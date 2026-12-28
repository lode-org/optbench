#!/usr/bin/env python3
"""Certify both true-surface IRC branches of a retained native saddle.

Each branch goes through optbench run. The driver calls rgsaddle_irc_step.
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
import sys
import time

import numpy as np

REPRO = Path(__file__).resolve().parents[1]
SOURCE = Path(os.environ.get("GPR_SOURCE_ROOT", REPRO.parent / "gpr_optim"))
sys.path.insert(0, str(SOURCE / "bench/baselines"))
sys.path.insert(0, str(SOURCE / "scripts"))
sys.path.insert(0, str(REPRO / "umaRuns/workflow/scripts"))


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def dump(path, report):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def branch_is_minimum(report, saddle_energy, force_tolerance):
    """A branch endpoint has measured small force, index zero, and lower energy."""
    force = report["max_force_eV_per_A"]
    energy = report["energy_eV"]
    return bool(np.isfinite(force) and np.isfinite(energy)
                and force <= force_tolerance and report["n_imaginary"] == 0
                and energy < saddle_energy)


from native_acceptance import native_connectivity_accepted as connectivity_accepted


def trace_branch(surface, saddle, masses, mode, library, *, direction=0,
                 dx=0.1, force_tolerance=0.0514221, max_steps=500):
    """Drive the owned IRC session; the callback evaluates the true surface.

    The library refuses a configuration of another ABI major, so the
    configuration states the major of the loaded library. Minor 0 selects the
    step of the published records: the energy minimum on the mass-weighted
    sphere of radius ``dx`` about the last point.
    """
    from baker_irc_rg import IrcConfig, Version, Report, SurfaceFn, load_lib

    x = np.ascontiguousarray(saddle, dtype=np.float64).reshape(-1)
    m = np.ascontiguousarray(masses, dtype=np.float64).reshape(-1)
    v = np.ascontiguousarray(mode, dtype=np.float64).reshape(-1)
    if (not m.size or x.size != 3 * m.size or v.size != x.size
            or not all(np.isfinite(a).all() for a in (x, m, v))
            or np.any(m <= 0) or np.linalg.norm(v) == 0
            or direction not in (0, 1) or max_steps < 1
            or not np.isfinite(dx) or dx <= 0
            or not np.isfinite(force_tolerance) or force_tolerance <= 0):
        raise ValueError("invalid IRC geometry, masses, mode, or controls")
    lib = load_lib(Path(library))
    lib.rgsaddle_abi_version.restype = ctypes.c_int
    major = lib.rgsaddle_abi_version() >> 16
    config = IrcConfig(version=Version(major, 0), flags=0, dx=dx,
                       force_tol=force_tolerance, force_gate=2,
                       max_move=0.2, max_inner=10, kind=0, direction=direction)
    calls = 0
    callback_errors = []

    def evaluate(position):
        nonlocal calls
        calls += 1
        energy, gradient = surface(position.reshape(-1, 3))
        gradient = np.asarray(gradient, dtype=float).reshape(-1)
        if gradient.size != x.size or not np.isfinite(energy) or not np.isfinite(gradient).all():
            raise ValueError("non-finite or malformed true-surface result")
        return float(energy), gradient

    def callback(_user, request_pointer):
        try:
            request = request_pointer.contents
            if request.version.major != major or request.n_atoms != m.size or request.n_images < 1:
                raise ValueError("invalid rgsaddle surface request")
            count = int(request.n_images)
            positions = np.ctypeslib.as_array(request.positions, shape=(count * x.size,))
            gradients = np.ctypeslib.as_array(request.gradients, shape=(count * x.size,))
            for index in range(count):
                start = index * x.size
                energy, gradient = evaluate(positions[start:start + x.size].copy())
                request.energies[index] = energy
                gradients[start:start + x.size] = gradient
            return 0
        except Exception as error:
            callback_errors.append(error)
            return -1

    native_surface = SurfaceFn(callback)
    double_pointer = ctypes.POINTER(ctypes.c_double)
    session = lib.rgsaddle_irc_create(
        ctypes.byref(config), m.size, x.ctypes.data_as(double_pointer),
        m.ctypes.data_as(double_pointer), v.ctypes.data_as(double_pointer))
    if not session:
        raise RuntimeError("rgsaddle IRC creation failed")
    path = []
    report = Report()
    try:
        for step in range(1, max_steps + 1):
            status = lib.rgsaddle_irc_step(session, native_surface, None, ctypes.byref(report))
            if callback_errors:
                raise RuntimeError(f"IRC oracle failed: {callback_errors[0]}") from callback_errors[0]
            if status != 0:
                raise RuntimeError(f"rgsaddle IRC step failed: {status}")
            position = np.empty_like(x)
            if lib.rgsaddle_irc_position(session, position.ctypes.data_as(double_pointer)) != 0:
                raise RuntimeError("rgsaddle IRC position failed")
            energy, gradient = evaluate(position)
            force = float(np.linalg.norm(gradient.reshape(-1, 3), axis=1).max())
            path.append({"step": step, "positions_A": position.reshape(-1, 3).tolist(),
                         "energy_eV": energy, "max_force_eV_per_A": force,
                         "arc_sqrt_amu_A": float(report.curvature),
                         "native_status": int(report.status), "oracle_calls": calls})
            if report.status == 1:
                break
        # Forces are minus the gradient. The certificate reads them back.
        forces = (-np.asarray(gradient, dtype=float)).reshape(-1, 3)
        return {"positions_A": path[-1]["positions_A"], "energy_eV": energy,
                "max_force_eV_per_A": force,
                "forces_eV_per_A": forces.tolist(),
                "native_converged": report.status == 1,
                "outer_steps": len(path), "oracle_calls": calls, "path": path}
    finally:
        lib.rgsaddle_irc_free(session)


def launch_irc(panel, reaction, request, output):
    """Send one branch through optbench run.

    The driver OptBench starts is what calls rgsaddle_irc_step.
    """
    named = os.environ.get("GPR_REPRO_ROOT", "")
    root = Path(named).resolve() if named else REPRO
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    from h2h.optbench_recorded import launch

    # The branch is traced by this file as the repository has it, not by a
    # frozen copy of it, so the two must be the same.
    tracer = root / "analysis" / Path(__file__).name
    if tracer.read_bytes() != Path(__file__).read_bytes():
        raise RuntimeError(f"{__file__} is not the copy that traces the branch, {tracer}")
    output = Path(output)
    request_path = output.with_name(output.stem + ".request.json")
    dump(request_path, request)
    argv = [
        "--request", str(request_path),
        "--output", str(output),
        "--direction", str(int(request["direction"])),
        "--dx", str(request["dx"]),
        "--max-steps", str(int(request["max_steps"])),
        "--force-tolerance", str(request["force_tolerance"]),
    ]
    runner = os.environ.get("OPTBENCH_PYTHON") or sys.executable
    code = launch(
        "native-irc", panel, [sys.executable], argv, output,
        reaction=str(reaction), seed=0, runner=runner, frozen=REPRO)
    if code != 0:
        raise RuntimeError(f"intrinsic reaction coordinate exited {code}")
    if not output.is_file():
        raise RuntimeError("intrinsic reaction coordinate wrote no branch")
    return json.loads(output.read_text(encoding="utf-8"))


def reuse_measured_endpoint(calculator, atoms, branch):
    """The branch already evaluated this minimum. Do not evaluate it again.

    Each branch runs in its own process, so this process has not seen the
    geometry. The certificate reads the energy and the forces first. Those
    two reads used to be one new call per branch.
    """
    forces = np.asarray(branch["forces_eV_per_A"], dtype=float)
    energy = float(branch["energy_eV"])
    if (forces.shape != (len(atoms), 3) or not np.isfinite(energy)
            or not np.isfinite(forces).all()):
        raise ValueError("the branch minimum has no usable energy or forces")
    positions = np.asarray(branch["positions_A"], dtype=float).reshape(len(atoms), 3)
    if not np.array_equal(atoms.positions, positions):
        atoms.set_positions(positions)
    calculator.results = {"energy": energy, "forces": np.array(forces, copy=True)}
    calculator.atoms = atoms.copy()


def certify_branch_endpoint(calculator, atoms, branch):
    """Certify the minimum the branch measured, without a second center call."""
    from validate_saddle import analyze_saddle

    atoms.set_positions(np.asarray(branch["positions_A"], dtype=float))
    reuse_measured_endpoint(calculator, atoms, branch)
    return analyze_saddle(atoms, displacement=0.01, frequency_tolerance=50.)


def has_frozen_atoms(atoms):
    """An empty CON FixAtoms mask leaves every Cartesian coordinate movable."""
    from ase.constraints import FixAtoms
    return any(not isinstance(constraint, FixAtoms) or len(constraint.get_indices()) > 0
               for constraint in atoms.constraints)


def run_connectivity(cell, data, build, output, *, dx=0.1, max_steps=500):
    from ase.io import read
    from baker_irc_rg import assign_baker
    from native_acceptance import native_saddle_accepted
    from oracle_stencil import OracleStencilCalculator
    from rgpot_uma_calculator import UmaEngineCalculator
    from run_native_case import write_positions
    from validate_saddle import analyze_saddle

    cell, data, build, output = map(Path, (cell, data, build, output))
    saved = json.loads((cell / "result.json").read_text())
    if not native_saddle_accepted(saved, reference_energy_rule="diagnostic"):
        raise ValueError("connectivity requires a measured native index-one saddle")
    output.mkdir(parents=True, exist_ok=True)
    if (output / "connectivity.json").exists():
        raise FileExistsError(output / "connectivity.json")
    spec = saved["case"]
    force_tolerance = saved["settings"]["force_tolerance"]
    model = data / spec["model"]
    if digest(model) != spec["sha256"]:
        raise ValueError("connectivity potential differs from the search potential")
    engine = build / "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so"
    library = build / "lib/librgsaddle.so"
    schema = SOURCE / "subprojects/rgpot/CppCore/rgpot/rpc/Potentials.capnp"
    saddle_path = cell / "saddle/pos.con"
    atoms = read(saddle_path)
    if has_frozen_atoms(atoms):
        raise ValueError("this molecular IRC certificate requires all atoms free")
    report = {"schema_version": 1, "status": "running", "passed": False,
              "case": spec, "source_result": str(cell / "result.json"),
              "source_result_sha256": digest(cell / "result.json"),
              "search_source_revision": saved["runtime"]["source_revision"],
              "search_calls": saved.get("search_calls"), "search_wall_s": saved.get("search_wall_s"),
              "input_total_oracle_calls": saved.get("total_oracle_calls"),
              "oracle_calls": 0, "force_tolerance_eV_per_A": force_tolerance,
              "frequency_tolerance_cm_inv": 50., "hessian_displacement_A": 0.01,
              "path_energy_tolerance_eV": 1.e-8,
              "method": "rgsaddle_gs2", "dx_sqrt_amu_A": dx, "max_steps": max_steps,
              "raw_search_result_unchanged": True,
              "provenance": {str(path): digest(path) for path in
                             (Path(__file__), SOURCE / "scripts/validate_saddle.py",
                              SOURCE / "scripts/rgpot_uma_calculator.py",
                              SOURCE / "bench/baselines/baker_irc_rg.py",
                              library, engine, schema, saddle_path, model)},
              "branches": {}}
    start = time.monotonic()
    calculator = None
    traced = 0
    dump(output / "progress.json", report)
    try:
        calculator = UmaEngineCalculator(model, engine, schema, charge=spec["charge"],
                                         spin=spec["spin"], task=spec["task"])
        stencil = cell / "saddle/oracle-stencil.json"
        if stencil.is_file():
            retained = OracleStencilCalculator(stencil)
            if not np.any(atoms.cell.array):
                atoms.set_cell(retained.cell)
            retained.attach(atoms)
            report["retained_stencil_sha256"] = digest(stencil)
        else:
            atoms.calc = calculator
        certificate = analyze_saddle(atoms, displacement=0.01, frequency_tolerance=50.)
        if certificate["n_imaginary"] != 1 or certificate["max_force_eV_per_A"] > force_tolerance:
            raise ValueError("saddle force/index certificate could not be reproduced")
        mode = np.asarray(certificate["imaginary_modes_cartesian"][0])
        report["saddle"] = certificate
        saddle = atoms.positions.copy()
        atoms.calc = calculator

        for direction, label in ((0, "forward"), (1, "reverse")):
            before = calculator.oracle_calls
            request = {
                "surface": "uma",
                "direction": direction,
                "dx": dx,
                "force_tolerance": force_tolerance,
                "max_steps": max_steps,
                "positions_A": saddle.reshape(-1, 3).tolist(),
                "masses_amu": np.asarray(atoms.get_masses(), dtype=float).tolist(),
                "mode_cartesian": np.asarray(mode, dtype=float).reshape(-1).tolist(),
                "library": str(library),
                "saddle_con": str(saddle_path),
                "model": str(model),
                "engine": str(engine),
                "schema": str(schema),
                "charge": spec["charge"],
                "spin": spec["spin"],
                "task": spec["task"],
                "source_root": str(SOURCE),
            }
            branch = launch_irc(spec.get("set", "baker"), spec["label"], request,
                                output / f"{label}.irc.json")
            branch["endpoint"] = certify_branch_endpoint(calculator, atoms, branch)
            branch["certified_minimum"] = branch_is_minimum(
                branch["endpoint"], certificate["energy_eV"], force_tolerance)
            trace_calls = int(branch["oracle_calls"])
            validation = calculator.oracle_calls - before
            branch["trace_oracle_calls"] = trace_calls
            branch["validation_oracle_calls"] = validation
            branch["oracle_calls"] = trace_calls + validation
            traced += trace_calls
            branch["highest_path_energy_above_saddle_eV"] = max(
                point["energy_eV"] - certificate["energy_eV"] for point in branch["path"])
            report["branches"][label] = branch
            write_positions(saddle_path, np.asarray(branch["positions_A"]), output / f"{label}.con")
            report["oracle_calls"] = calculator.oracle_calls + traced
            report["wall_s"] = time.monotonic() - start
            dump(output / "progress.json", report)
        endpoints = data / spec["endpoints"]
        forward, reverse = (report["branches"][label] for label in ("forward", "reverse"))
        report["endpoint_comparison"] = assign_baker(
            np.asarray(forward["positions_A"]), np.asarray(reverse["positions_A"]),
            read(endpoints / "reactant.con").positions, read(endpoints / "product.con").positions)
        report["endpoint_comparison"]["role"] = "diagnostic; input atom identities retained"
        report["passed"] = connectivity_accepted(report)
        report["status"] = "finished"
        return report
    except Exception as error:
        report["status"] = "error"
        report["error"] = str(error)
        raise
    finally:
        report["wall_s"] = time.monotonic() - start
        if calculator is not None:
            report["oracle_calls"] = calculator.oracle_calls + traced
            calculator.close()
        report["total_oracle_calls_including_connectivity"] = (
            report["input_total_oracle_calls"] + report["oracle_calls"]
            if report["input_total_oracle_calls"] is not None else None)
        dump(output / "connectivity.json", report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--cell", type=Path)
    selection.add_argument("--selection", type=Path)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--dx", type=float, default=0.1)
    parser.add_argument("--max-steps", type=int, default=500)
    args = parser.parse_args()
    if args.selection:
        index = int(os.environ["SLURM_ARRAY_TASK_ID"])
        item = json.loads(args.selection.read_text())[index]
        args.cell = Path(item["cell"])
        if digest(args.cell / "result.json") != item["source_result_sha256"]:
            raise ValueError("selected saddle result changed")
        args.output = args.output / item["set"] / item["label"]
    result = run_connectivity(args.cell, args.data, args.build, args.output,
                              dx=args.dx, max_steps=args.max_steps)
    print(json.dumps({key: result[key] for key in ("status", "passed", "oracle_calls", "wall_s")}))
    return 0 if result["passed"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
