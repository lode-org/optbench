#!/usr/bin/env python3
"""Audit a reference geometry by refining it on the native oracle with rgsaddle."""
from __future__ import annotations

import argparse
import ctypes as ct
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from ase.io import read, write


class Version(ct.Structure):
    _fields_ = [("major", ct.c_uint32), ("minor", ct.c_uint32)]


DoublePointer = ct.POINTER(ct.c_double)


class SurfaceRequest(ct.Structure):
    _fields_ = [("version", Version), ("flags", ct.c_uint64),
                ("n_images", ct.c_int64), ("n_atoms", ct.c_int64),
                ("positions", DoublePointer), ("energies", DoublePointer),
                ("gradients", DoublePointer)]


class SaddleConfig(ct.Structure):
    _fields_ = [("version", Version), ("flags", ct.c_uint64),
                ("delta", ct.c_double), ("force_tol", ct.c_double),
                ("force_gate", ct.c_int32), ("order", ct.c_int64)]


class Report(ct.Structure):
    _fields_ = [("version", Version), ("flags", ct.c_uint64),
                ("status", ct.c_int32), ("reserved", ct.c_int32),
                ("max_force", ct.c_double), ("ci_index", ct.c_int64),
                ("iteration", ct.c_int64), ("curvature", ct.c_double),
                ("rotations", ct.c_int64)]


SurfaceCallback = ct.CFUNCTYPE(ct.c_int, ct.c_void_p, ct.POINTER(SurfaceRequest))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--geometry", type=Path, required=True)
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--runtime", type=Path, required=True)
    parser.add_argument("--saddle-library", type=Path,
                        help="use a separately verified rgsaddle shared library")
    parser.add_argument("--seed-measured-mode", action=argparse.BooleanOptionalAction,
                        default=True, help="seed P-RFO with the reference's measured Cartesian mode")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--charge", type=int, required=True)
    parser.add_argument("--spin", type=int, required=True)
    parser.add_argument("--force-tolerance", type=float, default=0.005)
    parser.add_argument("--max-steps", type=int, default=200)
    args = parser.parse_args()
    sys.path.insert(0, str(args.source / "scripts"))
    from rgpot_uma_calculator import UmaEngineCalculator
    from validate_saddle import analyze_saddle, central_difference_hessian, projector_rigid

    args.output.mkdir(parents=True, exist_ok=True)
    library = args.saddle_library or args.runtime / "lib/librgsaddle.so"
    engine = args.runtime / "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so"
    schema = args.source / "subprojects/rgpot/CppCore/rgpot/rpc/Potentials.capnp"
    inputs = [args.geometry, args.model, library, engine, schema,
              args.source / "scripts/rgpot_uma_calculator.py",
              args.source / "scripts/validate_saddle.py", Path(__file__)]
    record = {"method": "rgsaddle Cartesian Sella P-RFO order 1",
              "seed_measured_mode": args.seed_measured_mode,
              "force_tolerance_eV_per_A": args.force_tolerance,
              "input_sha256": {str(path): hashlib.file_digest(path.open("rb"), "sha256").hexdigest()
                               for path in inputs}}
    atoms = read(args.geometry)
    atoms.calc = UmaEngineCalculator(args.model, engine, schema,
                                    charge=args.charge, spin=args.spin)
    record["initial_energy_eV"] = float(atoms.get_potential_energy())
    record["initial_max_force_eV_per_A"] = float(np.linalg.norm(atoms.get_forces(), axis=1).max())
    lib = ct.CDLL(str(library))
    lib.rgsaddle_sella_saddle_create.argtypes = [ct.POINTER(SaddleConfig), ct.c_int64, DoublePointer, DoublePointer]
    lib.rgsaddle_sella_saddle_create.restype = ct.c_void_p
    lib.rgsaddle_sella_saddle_step.argtypes = [ct.c_void_p, SurfaceCallback, ct.c_void_p, ct.POINTER(Report)]
    lib.rgsaddle_sella_saddle_step.restype = ct.c_int
    lib.rgsaddle_sella_saddle_position.argtypes = [ct.c_void_p, DoublePointer]
    lib.rgsaddle_sella_saddle_position.restype = ct.c_int
    lib.rgsaddle_sella_saddle_free.argtypes = [ct.c_void_p]
    lib.rgsaddle_sella_saddle_free.restype = None
    positions = np.ascontiguousarray(atoms.positions, dtype=np.float64)
    masses = np.ascontiguousarray(atoms.get_masses(), dtype=np.float64)
    config = SaddleConfig(Version(1, 0), 0, 0.1, args.force_tolerance, 2, 1)
    session = lib.rgsaddle_sella_saddle_create(ct.byref(config), len(atoms),
        positions.ctypes.data_as(DoublePointer), masses.ctypes.data_as(DoublePointer))
    if not session:
        raise RuntimeError("rgsaddle refused the reference saddle session")
    errors = []

    @SurfaceCallback
    def surface(_, request_pointer):
        try:
            request = request_pointer.contents
            if request.n_atoms != len(atoms) or request.n_images <= 0:
                raise ValueError("unexpected rgsaddle surface dimensions")
            count = request.n_images
            xyz = np.ctypeslib.as_array(request.positions, shape=(count * 3 * len(atoms),)).reshape(count, len(atoms), 3)
            gradients = np.ctypeslib.as_array(request.gradients, shape=(count * 3 * len(atoms),)).reshape(count, len(atoms), 3)
            for image in range(count):
                atoms.set_positions(xyz[image])
                request.energies[image] = atoms.get_potential_energy()
                gradients[image] = -atoms.get_forces()
            return 0
        except Exception as error:
            errors.append(str(error))
            return -1

    report = Report()
    try:
        if args.seed_measured_mode:
            lib.rgsaddle_sella_saddle_seed_mode.argtypes = [ct.c_void_p, DoublePointer, ct.c_double]
            lib.rgsaddle_sella_saddle_seed_mode.restype = ct.c_int
            # Unit masses give the Cartesian Hessian and Euclidean rigid
            # projector. The final frequency certificate uses physical masses.
            cartesian = atoms.copy()
            cartesian.set_masses(np.ones(len(atoms)))
            cartesian.calc = atoms.calc
            hessian = central_difference_hessian(cartesian, 0.01)
            projector = projector_rigid(cartesian)
            projected = projector @ hessian @ projector
            values, vectors = np.linalg.eigh(0.5 * (projected + projected.T))
            mode = np.ascontiguousarray(vectors[:, 0])
            curvature = float(values[0])
            if not np.isfinite(curvature) or curvature >= 0.0:
                raise RuntimeError("reference has no measured negative Cartesian mode")
            status = lib.rgsaddle_sella_saddle_seed_mode(
                session, mode.ctypes.data_as(DoublePointer), curvature)
            if status != 0:
                raise RuntimeError(f"rgsaddle refused the measured reference mode: {status}")
            record["initial_mode"] = {
                "curvature_eV_per_A2": curvature,
                "mode": mode.tolist(),
                "projected_spectrum_eV_per_A2": values.tolist(),
                "hessian_eV_per_A2": hessian.tolist(),
                "oracle_calls_including_initial_force": atoms.calc.oracle_calls,
                "displacement_A": 0.01,
            }
            (args.output / "initial-mode.json").write_text(json.dumps(record["initial_mode"], indent=2) + "\n")
        with (args.output / "trajectory.jsonl").open("w") as trace:
            for step in range(args.max_steps):
                status = lib.rgsaddle_sella_saddle_step(session, surface, None, ct.byref(report))
                if status != 0 or errors:
                    raise RuntimeError(f"rgsaddle step failed: {status}, {errors}")
                if lib.rgsaddle_sella_saddle_position(session, positions.ctypes.data_as(DoublePointer)) != 0:
                    raise RuntimeError("rgsaddle refused the current position")
                atoms.set_positions(positions)
                row = {"step": step + 1, "oracle_calls": atoms.calc.oracle_calls,
                       "energy_eV": float(atoms.get_potential_energy()),
                       "max_force_eV_per_A": float(np.linalg.norm(atoms.get_forces(), axis=1).max()),
                       "native_status": report.status}
                trace.write(json.dumps(row) + "\n")
                trace.flush()
                print(json.dumps(row), flush=True)
                if report.status == 1:
                    break
        record["search_oracle_calls"] = atoms.calc.oracle_calls
        write(args.output / "refined.xyz", atoms, format="xyz")
        record["validation"] = analyze_saddle(atoms)
        record["total_oracle_calls"] = atoms.calc.oracle_calls
        record["converged"] = (report.status == 1 and
            record["validation"]["max_force_eV_per_A"] <= args.force_tolerance and
            record["validation"]["n_imaginary"] == 1)
        record["energy_change_eV"] = record["validation"]["energy_eV"] - record["initial_energy_eV"]
    finally:
        lib.rgsaddle_sella_saddle_free(session)
        (args.output / "refinement.json").write_text(json.dumps(record, indent=2) + "\n")
    return 0 if record["converged"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
