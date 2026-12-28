"""Measure and retain an independent Cartesian Hessian at a saved geometry."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np
from ase.io import read

from replay_observation_archive import Archive, load_library


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()



def retain_stencil(stencil, output, library):
    """Persist validated native measurements without evaluating a potential."""
    cell = stencil.cell
    if not np.allclose(cell, np.diag(np.diag(cell)), rtol=0, atol=1e-12):
        raise ValueError("the molecular observation archive requires an orthogonal cell")
    expected = [(tuple(point), tuple(-gradient), float(energy))
                for point, gradient, energy in
                zip(stencil.positions, stencil.gradients, stencil.energies)]
    output.mkdir(parents=True, exist_ok=True)
    archive = Archive(library, output / "obs-archive", stencil.numbers.tolist(),
                      np.diag(cell).tolist())
    try:
        recovered = archive.rows()
        if recovered != expected[:len(recovered)]:
            raise ValueError("existing archive differs from the native stencil")
        for row in expected[len(recovered):]:
            archive.append(row)
        if archive.rows() != expected:
            raise RuntimeError("the observation archive changed native measurements")
    finally:
        archive.close()


def measure_stencil(atoms, calculator, displacement, output, library, directions=None):
    center = atoms.positions.copy()
    dimension = center.size
    points = [center.ravel().copy()]
    axes = np.eye(dimension) if directions is None else np.asarray(directions, dtype=float).T
    if axes.ndim != 2 or axes.shape[1] != dimension or not np.isfinite(axes).all():
        raise ValueError("stencil directions have an invalid shape or values")
    if not np.allclose(axes @ axes.T, np.eye(len(axes)), rtol=0, atol=1e-12):
        raise ValueError("stencil directions must be orthonormal")
    for axis in axes:
        points.extend((center.ravel() + displacement * axis,
                       center.ravel() - displacement * axis))
    cell = atoms.cell.array
    if not np.allclose(cell, np.diag(np.diag(cell)), rtol=0, atol=1e-12):
        raise ValueError("the molecular observation archive requires an orthogonal cell")
    archive = Archive(library, output / "obs-archive", atoms.numbers.tolist(),
                      np.diag(cell).tolist())
    energies, gradients = [], []
    start_calls = calculator.oracle_calls
    started = time.monotonic()
    try:
        with (output / "observations.jsonl").open("w") as trace:
            for index, point in enumerate(points):
                atoms.set_positions(point.reshape(-1, 3))
                calculator.calculate(atoms)
                energy = float(calculator.results["energy"])
                forces = np.asarray(calculator.results["forces"], dtype=float)
                energies.append(energy)
                gradients.append((-forces).ravel().tolist())
                archive.append((tuple(point), tuple(forces.ravel()), energy))
                archive.check(library.rkrdb_archive_flush(archive.handle))
                row = {"measurement": index, "positions_A": point.tolist(),
                       "energy_eV": energy, "forces_eV_per_A": forces.tolist(),
                       "oracle_calls": calculator.oracle_calls - start_calls}
                trace.write(json.dumps(row) + "\n")
                trace.flush()
                if index % 20 == 0:
                    print(json.dumps({"measurement": index, "of": len(points),
                                      "elapsed_seconds": time.monotonic() - started}), flush=True)
        recovered = archive.rows()
        if len(recovered) != len(points):
            raise RuntimeError("the observation archive lost measured rows")
        for index, (positions, forces, energy) in enumerate(recovered):
            np.testing.assert_array_equal(positions, points[index])
            np.testing.assert_array_equal(forces, -np.asarray(gradients[index]))
            if energy != energies[index]:
                raise RuntimeError("the observation archive changed a measured energy")
    finally:
        archive.close()
        atoms.set_positions(center)
    calls = calculator.oracle_calls - start_calls
    if calls != len(points):
        raise RuntimeError("measured calls differ from the requested stencil")
    stencil = {"schema_version": 1, "complete": True,
               "displacement_A": displacement, "wall_s": time.monotonic() - started,
               "oracle_calls": calls, "atomic_numbers": atoms.numbers.tolist(),
               "cell_A": cell.ravel().tolist(), "positions_A": np.asarray(points).tolist(),
               "energies_eV": energies, "gradients_eV_per_A": gradients}
    if directions is not None:
        stencil["directions"] = axes.T.tolist()
    path = output / "oracle-stencil.json"
    path.write_text(json.dumps(stencil) + "\n")
    return path, stencil



def measure_refinement(atoms, calculator, positions, output, library):
    """Measure an owned refinement batch and verify its persistent raw rows."""
    center = atoms.positions.copy()
    points = np.asarray(positions, dtype=float)
    if points.ndim != 2 or points.shape[1] != center.size or not np.isfinite(points).all():
        raise ValueError("invalid index refinement positions")
    cell = atoms.cell.array
    if not np.allclose(cell, np.diag(np.diag(cell)), rtol=0, atol=1e-12):
        raise ValueError("the molecular observation archive requires an orthogonal cell")
    archive = Archive(library, output / "obs-archive", atoms.numbers.tolist(),
                      np.diag(cell).tolist())
    recovered = archive.rows()
    existing = len(recovered)
    expected, gradients = [], []
    start_calls = calculator.oracle_calls
    started = time.monotonic()
    trace_path = output / "index-refinement.jsonl"
    try:
        with trace_path.open("a+") as trace:
            trace.seek(0)
            retained = [json.loads(line) for line in trace]
            count = len(retained)
            if ([row["measurement"] for row in retained] != list(range(count))
                    or [row["oracle_calls"] for row in retained] != list(range(1, count + 1))):
                raise ValueError("index refinement trace has inconsistent measurement counts")
            rows = [(tuple(row["positions_A"]),
                     tuple(np.asarray(row["forces_eV_per_A"]).ravel()), row["energy_eV"])
                    for row in retained]
            if count > existing or recovered[existing - count:] != rows:
                raise ValueError("index refinement trace differs from the observation archive")
            for index, point in enumerate(points):
                atoms.set_positions(point.reshape(-1, 3))
                calculator.calculate(atoms)
                energy = float(calculator.results["energy"])
                forces = np.asarray(calculator.results["forces"], dtype=float)
                if forces.shape != center.shape or not np.isfinite(forces).all() or not np.isfinite(energy):
                    raise ValueError("invalid oracle result in index refinement")
                row = (tuple(point), tuple(forces.ravel()), energy)
                archive.append(row)
                archive.check(library.rkrdb_archive_flush(archive.handle))
                expected.append(row)
                gradients.append((-forces).ravel().copy())
                trace.write(json.dumps({"measurement": count + index, "positions_A": point.tolist(),
                                        "energy_eV": energy, "forces_eV_per_A": forces.tolist(),
                                        "oracle_calls": count + calculator.oracle_calls - start_calls}) + "\n")
                trace.flush()
        if archive.rows()[existing:] != expected:
            raise RuntimeError("the observation archive changed index refinement measurements")
    finally:
        archive.close()
        atoms.set_positions(center)
    calls = calculator.oracle_calls - start_calls
    if calls != len(points):
        raise RuntimeError("index refinement oracle calls differ from the owned batch")
    return np.asarray(gradients), {"oracle_calls": calls,
                                   "wall_s": time.monotonic() - started,
                                   "trace_sha256": digest(trace_path),
                                   "archive_roundtrip_verified": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--geometry", type=Path, required=True)
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--runtime", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--charge", type=int, required=True)
    parser.add_argument("--spin", type=int, required=True)
    parser.add_argument("--displacement", type=float, required=True)
    parser.add_argument("--measurements", type=Path,
                        help="reanalyze a complete retained JSONL stencil without oracle calls")
    args = parser.parse_args()
    if not np.isfinite(args.displacement) or args.displacement <= 0:
        parser.error("displacement must be finite and positive")
    sys.path.insert(0, str(args.source / "scripts"))
    from oracle_stencil import OracleStencilCalculator
    from rgpot_uma_calculator import UmaEngineCalculator
    from validate_saddle import analyze_saddle, central_difference_hessian, vibrational_basis

    args.output.mkdir(parents=True, exist_ok=True)
    engine = args.runtime / "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so"
    schema = args.source / "subprojects/rgpot/CppCore/rgpot/rpc/Potentials.capnp"
    database = args.runtime / "lib/libreadcon_db.so"
    inputs = [args.geometry, args.model, engine, schema, database, Path(__file__),
              Path(__file__).with_name("replay_observation_archive.py"),
              args.source / "scripts/rgpot_uma_calculator.py",
              args.source / "scripts/validate_saddle.py",
              args.source / "scripts/oracle_stencil.py"]
    provenance = {"input_sha256": {str(path): digest(path) for path in inputs},
                  "displacement_A": args.displacement,
                  "charge": args.charge, "spin": args.spin, "task": "omol"}
    if args.measurements:
        provenance["retained_measurements_sha256"] = digest(args.measurements)
    (args.output / "inputs.json").write_text(json.dumps(provenance, indent=2) + "\n")
    atoms = read(args.geometry)
    started = time.monotonic()
    archive_path = args.output / "obs-archive/observations.rdb/data.mdb"
    if args.measurements:
        rows = [json.loads(line) for line in args.measurements.read_text().splitlines()]
        if [row["measurement"] for row in rows] != list(range(6 * len(atoms) + 1)):
            raise ValueError("the retained trace is not a complete ordered stencil")
        if [row["oracle_calls"] for row in rows] != list(range(1, len(rows) + 1)):
            raise ValueError("the retained trace has inconsistent oracle counts")
        measured_inputs = json.loads((args.measurements.parent / "inputs.json").read_text())
        for key in ("displacement_A", "charge", "spin", "task"):
            if measured_inputs[key] != provenance[key]:
                raise ValueError(f"retained input differs: {key}")
        for original in (args.geometry, args.model, engine, schema):
            if measured_inputs["input_sha256"][str(original)] != digest(original):
                raise ValueError(f"retained input checksum differs: {original}")
        elapsed_bound = json.loads((args.measurements.parent / "result.json").read_text())["elapsed_seconds"]
        stencil = {"schema_version": 1, "complete": True,
                   "displacement_A": args.displacement, "wall_s": elapsed_bound,
                   "oracle_calls": len(rows), "atomic_numbers": atoms.numbers.tolist(),
                   "cell_A": atoms.cell.array.ravel().tolist(),
                   "positions_A": [row["positions_A"] for row in rows],
                   "energies_eV": [row["energy_eV"] for row in rows],
                   "gradients_eV_per_A": [(-np.asarray(row["forces_eV_per_A"])).ravel().tolist()
                                          for row in rows]}
        path = args.output / "oracle-stencil.json"
        path.write_text(json.dumps(stencil) + "\n")
        initialization = 0.0
        archive_path = args.measurements.parent / "obs-archive/observations.rdb/data.mdb"
    else:
        calculator = UmaEngineCalculator(args.model, engine, schema,
                                        charge=args.charge, spin=args.spin)
        initialization = time.monotonic() - started
        try:
            path, stencil = measure_stencil(atoms, calculator, args.displacement,
                                            args.output, load_library(database))
        finally:
            calculator.close()
    stored = OracleStencilCalculator(path)
    stored.attach(atoms)
    report = analyze_saddle(atoms, displacement=args.displacement)
    hessian = central_difference_hessian(atoms, args.displacement)
    basis = vibrational_basis(atoms)
    reduced = basis.T @ hessian @ basis
    eigenvalues, vectors = np.linalg.eigh(0.5 * (reduced + reduced.T))
    gradients = np.asarray(stencil["gradients_eV_per_A"])
    raw = ((gradients[1::2] - gradients[2::2]) / (2 * args.displacement)).T
    numerical = {"mass_weighted_hessian": hessian.tolist(),
                 "cartesian_hessian": (0.5 * (raw + raw.T)).tolist(),
                 "cartesian_antisymmetric_norm": float(np.linalg.norm(raw - raw.T, ord=2)),
                 "vibrational_eigenvalues": eigenvalues.tolist(),
                 "vibrational_modes_mass_weighted": (basis @ vectors).T.tolist()}
    (args.output / "hessian.json").write_text(json.dumps(numerical, indent=2) + "\n")
    report.update({"displacement_A": args.displacement,
                   "oracle_calls": stencil["oracle_calls"],
                   "additional_analysis_oracle_calls": stored.oracle_calls,
                   "additional_measurement_oracle_calls": 0 if args.measurements else stencil["oracle_calls"],
                   "measurement_wall_is_upper_bound": bool(args.measurements),
                   "archive_roundtrip_verified": not bool(args.measurements),
                   "measurements_used": stored.measurements_used,
                   "measurement_wall_s": stencil["wall_s"],
                   "model_initialization_seconds": initialization,
                   "elapsed_seconds": time.monotonic() - started,
                   "oracle_stencil_sha256": digest(path),
                   "observation_archive_sha256": digest(archive_path),
                   "hessian_sha256": digest(args.output / "hessian.json")})
    (args.output / "certificate.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({key: report[key] for key in (
        "n_imaginary", "max_force_eV_per_A", "imaginary_frequencies_cm_inv",
        "n_dof", "oracle_calls", "elapsed_seconds")}), flush=True)


if __name__ == "__main__":
    main()
