#!/usr/bin/env python3
"""Certify both true-surface IRC branches of a retained native saddle.

OptBench starts one driver per branch. Each driver calls rgsaddle_irc_trace.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import time

import numpy as np

REPRO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPRO / "scripts"))
from build_validation_native import default_source_root  # noqa: E402

SOURCE = Path(os.environ.get("GPR_SOURCE_ROOT") or default_source_root(REPRO))
sys.path.insert(0, str(REPRO / "h2h/string_panel"))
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
                and 0.0 <= force <= force_tolerance and report["n_imaginary"] == 0
                and report.get("n_unresolved_vibrational_modes") == 0
                and energy < saddle_energy)


import native_certificate
from native_certificate import trace_branch
from native_acceptance import native_connectivity_accepted as connectivity_accepted


def launch_irc(panel, reaction, request, output):
    """Send one branch through optbench run.

    The OptBench driver visits each point through rgsaddle_irc_trace.
    """
    named = os.environ.get("GPR_REPRO_ROOT", "")
    root = Path(named).resolve() if named else REPRO
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    from h2h.optbench_recorded import launch

    # OptBench imports its own copy of this tracer.
    # A frozen copy that is not the campaign file does not start.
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


def terminal_values(branch, count):
    """Return one measured geometry, its energy and its forces in atom order."""
    positions = np.asarray(branch["positions_A"], dtype=float)
    forces = np.asarray(branch["forces_eV_per_A"], dtype=float)
    energy = float(branch["energy_eV"])
    if (positions.shape != (count, 3) or forces.shape != positions.shape
            or not np.isfinite(positions).all() or not np.isfinite(energy)
            or not np.isfinite(forces).all()):
        raise ValueError("the branch minimum has no usable geometry, energy or forces")
    return positions, energy, forces


def terminal_observation(core, branch, count):
    """Use the final surface answer only at the last accepted point of this branch."""
    xyz, energy, forces = terminal_values(branch, count)
    last = branch["path"][-1]
    ordinal = branch["terminal_oracle_call"]
    if (type(ordinal) is not int or not 0 < ordinal <= last["oracle_calls"]
            or energy.hex() != float(last["energy_eV"]).hex()
            or xyz.tobytes() != np.asarray(last["positions_A"], dtype=float).tobytes()):
        raise ValueError("wrong terminal IRC measurement")
    row = core.Observation()
    row.R = xyz.reshape(1, -1)
    row.E = np.array([[energy]])
    row.G = -forces.reshape(1, -1)
    return row


def reuse_measured_endpoint(calculator, atoms, branch):
    """The branch already evaluated this minimum. Do not evaluate it again.

    Each branch runs in its own process, so this process has not seen the
    geometry. The certificate reads the energy and the forces first. Those
    two reads used to be one new call per branch.
    """
    positions, energy, forces = terminal_values(branch, len(atoms))
    if atoms.positions.tobytes() != positions.tobytes():
        atoms.set_positions(positions, apply_constraint=False)
    calculator.results = {"energy": energy, "forces": np.array(forces, copy=True)}
    calculator.atoms = atoms.copy()


def certify_branch_endpoint(calculator, atoms, branch):
    """Certify the minimum the branch measured, without a second center call."""
    from validate_saddle import analyze_saddle

    atoms.set_positions(
        np.asarray(branch["positions_A"], dtype=float), apply_constraint=False)
    reuse_measured_endpoint(calculator, atoms, branch)
    return analyze_saddle(atoms, displacement=0.01, frequency_tolerance=50.)


def has_frozen_atoms(atoms):
    """An empty CON FixAtoms mask leaves every Cartesian coordinate movable."""
    from ase.constraints import FixAtoms
    return any(not isinstance(constraint, FixAtoms) or len(constraint.get_indices()) > 0
               for constraint in atoms.constraints)


def provider_total(cell, saved):
    """Require measured driver costs or a fingerprinted gallery entry."""
    from native_oracle_cost import PUBLICATION, reconcile_evaluations
    if (cell / "band/gprn.log").is_file():
        return reconcile_evaluations(cell, saved)["total"]
    if saved["runtime"]["source_revision"] == PUBLICATION:
        import csv
        with (REPRO / "analysis/primary-costs.csv").open() as stream:
            entries = [row for row in csv.DictReader(stream)
                       if (row["panel"], row["label"]) == (saved["case"]["set"], saved["case"]["label"])]
        if len(entries) != 1 or entries[0]["result_sha256"] != digest(cell / "result.json"):
            raise ValueError("the gallery result does not match its provider ledger")
        return int(entries[0]["total"])
    raise ValueError("missing driver logs for the connectivity cost ledger")


def reaction_accepted(report):
    """An index-one path must descend to two distinct, assigned minima."""
    match = report.get("endpoint_comparison", {})
    return bool(connectivity_accepted(report) and match.get("connected") is True
                and match.get("ambiguous") is False and match.get("unresolved") is False)


def launch_origin(measured, positions, masses, library, dx, saved, remeasure):
    """Select a single origin for both branches without changing the deposit."""
    from native_acceptance import native_saddle_accepted, saddle_force_key

    if not native_saddle_accepted(dict(saved, validation=measured.report),
                                  reference_energy_rule="diagnostic"):
        raise ValueError("saddle force/index certificate could not be reproduced")
    modes = measured.mass_weighted_modes
    shift = native_certificate.launch_shift(
        masses, measured.forces, measured.curvatures, modes, library, dx=dx)
    origin = positions + shift
    key = saddle_force_key(saved)
    evidence = {
        "method": "radius_limited_vibrational_newton",
        "input_positions_A": positions.tolist(), "positions_A": origin.tolist(),
        "shift_A": shift.tolist(), "masses_amu": masses.tolist(),
        "force_key": key, "forces_eV_per_A": measured.forces.tolist(),
        "curvatures_eV_per_A2_amu": measured.curvatures.tolist(),
        "mass_weighted_modes": modes.tolist(),
    }
    certificate = measured.report
    if np.any(shift):
        candidate = remeasure(origin.copy())
        if (not native_saddle_accepted(dict(saved, validation=candidate),
                                       reference_energy_rule="diagnostic")
                or not candidate[key] < certificate[key]):
            raise ValueError("IRC launch correction did not reduce the force at an index-one saddle")
        certificate = evidence["certificate"] = candidate
    return origin, certificate, evidence


def check_endpoint(branch, label, position, columns, output, calculator, remeasure):
    """Keep the full measured stencil and the centre and mode probe ledger."""
    if label not in ("forward", "reverse") or "initial_endpoint" in branch:
        raise ValueError("unexpected endpoint measurement")
    if "endpoint" in branch:
        previous = branch["endpoint"]
        if not previous["n_imaginary"] and not previous["n_unresolved_vibrational_modes"]:
            raise ValueError("an accepted end must not be remeasured")
        branch["initial_endpoint"] = {
            "certificate": previous,
            "positions_A": branch["relaxed_positions_A"],
            "columns_sha256": branch["columns_sha256"],
            "validation_oracle_calls": branch["validation_oracle_calls"],
        }
    attempt = int("initial_endpoint" in branch)
    raw = np.asarray(columns, dtype="<f8", order="C")
    if raw.shape != (position.size, position.size) or not np.isfinite(raw).all():
        raise ValueError("invalid raw Cartesian columns")
    path = output / f"{label}-{attempt}.f64"
    path.write_bytes(raw.tobytes())
    branch["columns_sha256"] = digest(path)
    # Keep the centre independent even if the calculator last visited it.
    before = calculator.oracle_calls
    calculator.reset()
    endpoint = remeasure(position, cartesian_columns=raw)
    calls = calculator.oracle_calls - before
    if calls != 1 + endpoint.get("index_refinement", {}).get("measurements", 0):
        raise ValueError("endpoint centre and mode probe ledger disagree")
    branch["validation_oracle_calls"] = branch.get("validation_oracle_calls", 0) + calls
    branch["endpoint"] = endpoint
    branch["relaxed_positions_A"] = position.tolist()
    return bool(endpoint["n_imaginary"] == 0 and endpoint["n_unresolved_vibrational_modes"] == 0)


def uma_files(data, build, spec):
    """Resolve the same measured potential for a descent and its independent replay."""
    model = data / spec["model"]
    if digest(model) != spec["sha256"]:
        raise ValueError("connectivity potential differs from the search potential")
    engine = build / "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so"
    schema = SOURCE / "subprojects/rgpot/CppCore/rgpot/rpc/Potentials.capnp"
    return model, engine, schema


def run_connectivity(cell, data, build, output, *, dx=0.1, max_steps=500):
    from ase.io import read
    from gpridge import _core
    from native_acceptance import native_saddle_accepted
    from oracle_stencil import OracleStencilCalculator
    from rgpot_uma_calculator import UmaEngineCalculator
    from run_native_case import write_positions
    from validate_saddle import measure_saddle, _live_refinement_evaluator

    cell, data, build, output = map(Path, (cell, data, build, output))
    saved = json.loads((cell / "result.json").read_text())
    if not native_saddle_accepted(saved, reference_energy_rule="diagnostic"):
        raise ValueError("connectivity requires a measured native index-one saddle")
    output.mkdir(parents=True, exist_ok=True)
    if (output / "connectivity.json").exists():
        raise FileExistsError(output / "connectivity.json")
    spec = saved["case"]
    force_tolerance = saved["settings"]["force_tolerance"]
    for name in ("reactant.con", "product.con"):
        path = Path(spec["endpoints"]) / name
        if digest(data / path) != spec["input_sha256"][str(path)]:
            raise ValueError(f"connectivity endpoint differs from the search input: {name}")
    model, engine, schema = uma_files(data, build, spec)
    library = build / "lib/librgsaddle.so"
    saddle_path = cell / "saddle/pos.con"
    atoms = read(saddle_path)
    if has_frozen_atoms(atoms):
        raise ValueError("this molecular IRC certificate requires all atoms free")
    report = {"schema_version": 6, "endpoint_method": "shared_cartesian_recheck",
              "terminal_measurement": "accepted_surface_row",
              "status": "running", "passed": False,
              "case": spec, "source_result": str(cell / "result.json"),
              "source_result_sha256": digest(cell / "result.json"),
              "search_source_revision": saved["runtime"]["source_revision"],
              "search_calls": saved.get("search_calls"), "search_wall_s": saved.get("search_wall_s"),
              "retained_total_oracle_calls": saved["total_oracle_calls"],
              "input_total_oracle_calls": provider_total(cell, saved),
              "oracle_calls": 0, "force_tolerance_eV_per_A": force_tolerance,
              "frequency_tolerance_cm_inv": 50., "hessian_displacement_A": 0.01,
              "path_energy_tolerance_eV": 1.e-8,
              "method": "rgsaddle_gs2", "dx_sqrt_amu_A": dx, "max_steps": max_steps,
              "raw_search_result_unchanged": True,
              "provenance": {str(path): digest(path) for path in
                             (Path(__file__), SOURCE / "scripts/validate_saddle.py",
                              SOURCE / "scripts/rgpot_uma_calculator.py",
                              Path(native_certificate.__file__),
                              Path(_core.__file__), library, engine, schema, saddle_path, model)},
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
            if digest(stencil) != saved["validation_run"]["stencil_sha256"]:
                raise ValueError("stored saddle stencil differs from the validated one")
            retained = OracleStencilCalculator(stencil)
            if not np.any(atoms.cell.array):
                atoms.set_cell(retained.cell)
            retained.attach(atoms)
            report["retained_stencil_sha256"] = digest(stencil)
        else:
            atoms.calc = calculator
        # A soft positive mode can require extra displacements. Evaluate
        # those on a distinct live copy so the archived stencil stays intact.
        probes = atoms.copy()
        probes.calc = calculator
        measured = measure_saddle(
            atoms, displacement=report["hessian_displacement_A"],
            frequency_tolerance=report["frequency_tolerance_cm_inv"],
            refinement_evaluator=_live_refinement_evaluator(probes),
        )
        report["saddle"] = measured.report
        before = calculator.oracle_calls
        atoms.calc = calculator

        def remeasure(origin, *, cartesian_columns=None):
            atoms.set_positions(origin, apply_constraint=False)
            return measure_saddle(
                atoms, cartesian_columns=cartesian_columns,
                displacement=report["hessian_displacement_A"],
                frequency_tolerance=report["frequency_tolerance_cm_inv"],
                refinement_evaluator=_live_refinement_evaluator(atoms),
            ).report

        saddle, certificate, launch = launch_origin(
            measured, atoms.positions.copy(), atoms.get_masses(), library, dx, saved, remeasure)
        report["launch"] = launch
        launch["input_oracle_calls"] = before
        launch["recheck_oracle_calls"] = calculator.oracle_calls - before
        report["saddle_oracle_calls"] = calculator.oracle_calls
        if "certificate" in launch:
            write_positions(saddle_path, saddle, output / "launch.con")
        mode = np.asarray(certificate["imaginary_modes_cartesian"][0])

        def evaluate(position):
            atoms.set_positions(position, apply_constraint=False)
            calculator.calculate(atoms)
            return calculator.results["energy"], -calculator.results["forces"].reshape(-1).copy()

        for direction, label in ((0, "forward"), (1, "reverse")):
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
            trace_calls = int(branch["oracle_calls"])
            branch["trace_oracle_calls"] = trace_calls
            traced += trace_calls
            branch["highest_path_energy_above_saddle_eV"] = max(
                point["energy_eV"] - certificate["energy_eV"] for point in branch["path"])
            report["branches"][label] = branch
            report["oracle_calls"] = calculator.oracle_calls + traced
            report["wall_s"] = time.monotonic() - start
            dump(output / "progress.json", report)

        endpoints = data / spec["endpoints"]
        reactant, product = (read(endpoints / name) for name in ("reactant.con", "product.con"))
        for end in (reactant, product):
            if not np.array_equal(end.numbers, atoms.numbers) or has_frozen_atoms(end):
                raise ValueError("the path and both deposits require the same free atom order")

        def gradient_at(position):
            energy, gradient = evaluate(position)
            return energy, gradient.reshape(-1, 3)

        before = calculator.oracle_calls
        branches = report["branches"]

        def check_minimum(label, xyz, columns):
            return check_endpoint(branches[label], label, xyz, columns, output, calculator, remeasure)

        comparison = _core.assess_traced_irc(
            gradient_at, atoms.numbers.tolist(), atoms.get_masses(), saddle,
            reactant.positions, product.positions,
            terminal_observation(_core, branches["forward"], len(atoms)),
            terminal_observation(_core, branches["reverse"], len(atoms)),
            force_tolerance, report["hessian_displacement_A"], check_minimum=check_minimum,
        )
        extra = sum(branch["validation_oracle_calls"] for branch in branches.values())
        matching_calls = calculator.oracle_calls - before - extra
        if (comparison["oracle_calls"] != matching_calls
                or sum(comparison[k] for k in ("deposit_calls", "forward_calls",
                                               "reverse_calls", "energy_calls")) != matching_calls):
            raise ValueError("the endpoint matcher and provider disagree on calls")
        for label in ("reactant", "product", "forward", "reverse"):
            comparison[label] = comparison[label].tolist()
        report["endpoint_comparison"] = comparison
        report["matching_oracle_calls"] = matching_calls
        for label, branch in branches.items():
            position = np.asarray(comparison[label])
            if position.tobytes() != np.asarray(branch["relaxed_positions_A"]).tobytes():
                raise ValueError("the assigned endpoint differs from the measured geometry")
            branch["certified_minimum"] = branch_is_minimum(
                branch["endpoint"], certificate["energy_eV"], force_tolerance)
            branch["oracle_calls"] = branch["trace_oracle_calls"] + branch["validation_oracle_calls"]
            write_positions(saddle_path, position, output / f"{label}.con")
        total = (report["saddle_oracle_calls"] + matching_calls
                 + sum(branch["oracle_calls"] for branch in branches.values()))
        if calculator.oracle_calls + traced != total:
            raise ValueError("the provider and the IRC cost ledger disagree")
        report["downhill_minima"] = connectivity_accepted(report)
        report["passed"] = reaction_accepted(report)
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
