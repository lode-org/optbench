"""gpridge_repro saddle certificate: 0.01 A stencil and rgsaddle GS2 IRC.

The frequency report matches analysis/validate_native_connectivity.py and
validate_baseline_saddle.py: a Cartesian central-difference Hessian,
displacement 0.01 A, rigid motion projected out, tolerance 50 cm^-1.
Connectivity is librgsaddle's GS2 tracer with the published controls
(dx 0.1, force tolerance 0.0514221, force gate 2, max move 0.2,
max inner 10, kind 0, both directions, at most 500 steps). The
configuration states the ABI major of the loaded library, which refuses
any other one, and minor 0, which selects the step of the published
records: the minimum on the sphere of radius dx about the last point.
A branch counts only when it converges to a measured minimum below the
saddle and the path never rises more than 1e-8 eV above the saddle.
"""
from __future__ import annotations

import ctypes as ct
from pathlib import Path

import numpy as np

FMAX = 0.0514221
FREQUENCY_TOLERANCE = 50.0
DISPLACEMENT = 0.01
# sqrt(eV / (u * Angstrom^2)) / (2 * pi * c) in cm^-1, CODATA 2018.
CM_PER_SQRT_EV_PER_A2_AMU = 521.4708983725064
LIBRARY = Path("/src/runtime/build-native/lib/librgsaddle.so")


class Version(ct.Structure):
    _fields_ = [("major", ct.c_uint32), ("minor", ct.c_uint32)]


DoublePointer = ct.POINTER(ct.c_double)


class SurfaceRequest(ct.Structure):
    _fields_ = [("version", Version), ("flags", ct.c_uint64),
                ("n_images", ct.c_int64), ("n_atoms", ct.c_int64),
                ("positions", DoublePointer), ("energies", DoublePointer),
                ("gradients", DoublePointer)]


class IrcConfig(ct.Structure):
    """Layout read by rgsaddle_irc_create at offsets 0x00, 0x10, 0x20, 0x28, 0x30, 0x38, 0x3c."""

    _fields_ = [("version", Version), ("flags", ct.c_uint64),
                ("dx", ct.c_double), ("force_tol", ct.c_double),
                ("force_gate", ct.c_int32), ("max_move", ct.c_double),
                ("max_inner", ct.c_int64), ("kind", ct.c_int32),
                ("direction", ct.c_int32)]


class Report(ct.Structure):
    _fields_ = [("version", Version), ("flags", ct.c_uint64),
                ("status", ct.c_int32), ("reserved", ct.c_int32),
                ("max_force", ct.c_double), ("ci_index", ct.c_int64),
                ("iteration", ct.c_int64), ("curvature", ct.c_double),
                ("rotations", ct.c_int64)]


SurfaceCallback = ct.CFUNCTYPE(ct.c_int, ct.c_void_p, ct.POINTER(SurfaceRequest))


def _library():
    lib = ct.CDLL(str(LIBRARY))
    lib.rgsaddle_abi_version.argtypes = []
    lib.rgsaddle_abi_version.restype = ct.c_int
    lib.rgsaddle_irc_create.argtypes = [
        ct.POINTER(IrcConfig), ct.c_int64, DoublePointer, DoublePointer, DoublePointer]
    lib.rgsaddle_irc_create.restype = ct.c_void_p
    lib.rgsaddle_irc_step.argtypes = [ct.c_void_p, SurfaceCallback, ct.c_void_p, ct.POINTER(Report)]
    lib.rgsaddle_irc_step.restype = ct.c_int
    lib.rgsaddle_irc_position.argtypes = [ct.c_void_p, DoublePointer]
    lib.rgsaddle_irc_position.restype = ct.c_int
    lib.rgsaddle_irc_free.argtypes = [ct.c_void_p]
    lib.rgsaddle_irc_free.restype = None
    return lib


def cartesian_hessian(gradients, displacement: float) -> np.ndarray:
    """Central difference. Stencil order is center, then +h/-h on each axis."""
    gradients = np.asarray(gradients, dtype=float)
    dimension = gradients.shape[1]
    raw = np.zeros((dimension, dimension))
    for axis in range(dimension):
        plus = gradients[1 + 2 * axis]
        minus = gradients[2 + 2 * axis]
        raw[:, axis] = (plus - minus) / (2.0 * displacement)
    return 0.5 * (raw + raw.T)


def _rigid_basis(positions, masses) -> np.ndarray:
    positions = np.asarray(positions, dtype=float).reshape(-1, 3)
    masses = np.asarray(masses, dtype=float)
    count = len(masses)
    center = (masses[:, None] * positions).sum(axis=0) / masses.sum()
    shifted = positions - center
    columns = []
    for axis in range(3):
        vector = np.zeros((count, 3))
        vector[:, axis] = np.sqrt(masses)
        columns.append(vector.ravel())
    inertia = np.zeros((3, 3))
    for index in range(count):
        vector = shifted[index]
        inertia += masses[index] * (np.dot(vector, vector) * np.eye(3) - np.outer(vector, vector))
    values, vectors = np.linalg.eigh(inertia)
    for axis in range(3):
        if values[axis] < 1e-10:
            continue
        axis_vector = vectors[:, axis]
        rotation = np.cross(shifted, axis_vector) * np.sqrt(masses)[:, None]
        columns.append(rotation.ravel())
    return np.column_stack(columns)


def analyze_stencil(positions, masses, gradients, *, displacement=DISPLACEMENT,
                    frequency_tolerance=FREQUENCY_TOLERANCE, energy=None, forces=None):
    """Frequency report from one Cartesian stencil. Rigid modes are projected out."""
    hessian = cartesian_hessian(gradients, displacement)
    masses = np.asarray(masses, dtype=float)
    weighted = np.repeat(masses, 3)
    mass_weighted = hessian / np.sqrt(np.outer(weighted, weighted))
    rigid = _rigid_basis(positions, masses)
    orthogonal, _ = np.linalg.qr(rigid)
    projector = np.eye(hessian.shape[0]) - orthogonal @ orthogonal.T
    projected = projector @ mass_weighted @ projector
    projected = 0.5 * (projected + projected.T)
    values, vectors = np.linalg.eigh(projected)
    frequencies = []
    for value in values:
        if abs(value) < 1e-8:
            frequencies.append(0.0)
        else:
            frequencies.append(float(np.sign(value) * np.sqrt(abs(value)) * CM_PER_SQRT_EV_PER_A2_AMU))
    frequencies = np.asarray(frequencies, dtype=float)
    vibrational = np.argsort(np.abs(values))[rigid.shape[1]:]
    vib_freq = frequencies[vibrational]
    imaginary = vibrational[vib_freq < -frequency_tolerance]
    unresolved = int(np.sum(np.abs(vib_freq) < frequency_tolerance))
    n_imag = int(imaginary.size)
    mode = None
    if n_imag:
        soft = imaginary[int(np.argmin(frequencies[imaginary]))]
        cartesian = (vectors[:, soft] / np.sqrt(weighted)).reshape(-1, 3)
        norm = np.linalg.norm(cartesian)
        if norm > 0:
            cartesian = cartesian / norm
        mode = cartesian
    max_force = None
    if forces is not None:
        max_force = float(np.linalg.norm(np.asarray(forces, dtype=float).reshape(-1, 3), axis=1).max())
    return {
        "energy_eV": None if energy is None else float(energy),
        "max_force_eV_per_A": max_force,
        "n_imaginary": n_imag,
        "n_unresolved_vibrational_modes": unresolved,
        "is_first_order_saddle": bool(n_imag == 1 and unresolved == 0 and max_force is not None and max_force <= FMAX),
        "frequencies_cm_inv": [float(value) for value in np.sort(frequencies)],
        "imaginary_modes_cartesian": None if mode is None else mode,
        "hessian_displacement_A": float(displacement),
        "frequency_tolerance_cm_inv": float(frequency_tolerance),
    }


def analyze_atoms(atoms, displacement=DISPLACEMENT, frequency_tolerance=FREQUENCY_TOLERANCE):
    """Measure a fresh Cartesian stencil on atoms.calc and certify it."""
    center = np.asarray(atoms.positions, dtype=float).copy()
    atoms.set_positions(center)
    energy = float(atoms.get_potential_energy())
    forces = np.asarray(atoms.get_forces(), dtype=float).copy()
    gradients = [(-forces).ravel()]
    for axis in range(center.size):
        for sign in (1.0, -1.0):
            point = center.ravel().copy()
            point[axis] += sign * displacement
            atoms.set_positions(point.reshape(-1, 3))
            force = np.asarray(atoms.get_forces(), dtype=float)
            gradients.append((-force).ravel())
    atoms.set_positions(center)
    ordered = gradients
    report = analyze_stencil(
        center, atoms.get_masses(), ordered, displacement=displacement,
        frequency_tolerance=frequency_tolerance, energy=energy, forces=forces)
    return report


def stencil_report(stencil: dict, atoms):
    """Certify the stencil gprn already wrote. No extra force calls."""
    gradients = np.asarray(stencil["gradients_eV_per_A"], dtype=float)
    center = np.asarray(stencil["positions_A"][0], dtype=float).reshape(-1, 3)
    energy = float(stencil["energies_eV"][0])
    forces = -gradients[0].reshape(-1, 3)
    return analyze_stencil(
        center, atoms.get_masses(), gradients,
        displacement=float(stencil["displacement_A"]),
        energy=energy, forces=forces)


def trace_irc(atoms, mode, *, direction: int, dx=0.1, max_steps=500):
    """One GS2 branch. The callback evaluates atoms.calc. Gradient is minus force."""
    lib = _library()
    count = len(atoms)
    positions = np.ascontiguousarray(atoms.positions, dtype=np.float64)
    masses = np.ascontiguousarray(atoms.get_masses(), dtype=np.float64)
    vector = np.ascontiguousarray(mode, dtype=np.float64).reshape(-1)
    major = lib.rgsaddle_abi_version() >> 16
    config = IrcConfig(Version(major, 0), 0, float(dx), FMAX, 2, 0.2, 10, 0, int(direction))
    session = lib.rgsaddle_irc_create(
        ct.byref(config), count,
        positions.ctypes.data_as(DoublePointer),
        masses.ctypes.data_as(DoublePointer),
        vector.ctypes.data_as(DoublePointer))
    if not session:
        raise RuntimeError("rgsaddle IRC creation failed")
    errors = []
    calls = {"n": 0}

    @SurfaceCallback
    def surface(_user, request_pointer):
        try:
            request = request_pointer.contents
            if request.n_atoms != count or request.n_images < 1:
                raise ValueError("invalid rgsaddle surface request")
            images = int(request.n_images)
            xyz = np.ctypeslib.as_array(request.positions, shape=(images * 3 * count,))
            gradients = np.ctypeslib.as_array(request.gradients, shape=(images * 3 * count,))
            for image in range(images):
                start = image * 3 * count
                atoms.set_positions(xyz[start:start + 3 * count].reshape(count, 3))
                energy = float(atoms.get_potential_energy())
                force = np.asarray(atoms.get_forces(), dtype=float).ravel()
                request.energies[image] = energy
                gradients[start:start + 3 * count] = -force
                calls["n"] += 1
            return 0
        except Exception as error:
            errors.append(error)
            return -1

    path = []
    report = Report()
    try:
        for step in range(1, max_steps + 1):
            status = lib.rgsaddle_irc_step(session, surface, None, ct.byref(report))
            if errors:
                raise RuntimeError(f"IRC oracle failed: {errors[0]}") from errors[0]
            if status != 0:
                raise RuntimeError(f"rgsaddle IRC step failed: {status}")
            current = np.empty(3 * count, dtype=np.float64)
            if lib.rgsaddle_irc_position(session, current.ctypes.data_as(DoublePointer)) != 0:
                raise RuntimeError("rgsaddle IRC position failed")
            atoms.set_positions(current.reshape(count, 3))
            energy = float(atoms.get_potential_energy())
            force = float(np.linalg.norm(atoms.get_forces(), axis=1).max())
            calls["n"] += 1
            path.append({"energy_eV": energy, "max_force_eV_per_A": force,
                         "native_status": int(report.status)})
            if report.status == 1:
                break
        return {
            "positions": np.asarray(atoms.positions, dtype=float).copy(),
            "energy_eV": path[-1]["energy_eV"] if path else None,
            "max_force_eV_per_A": path[-1]["max_force_eV_per_A"] if path else None,
            "native_converged": bool(path and report.status == 1),
            "outer_steps": len(path),
            "oracle_calls": calls["n"],
            "path_energies": [point["energy_eV"] for point in path],
        }
    finally:
        lib.rgsaddle_irc_free(session)


def connect(atoms, mode, saddle_energy: float):
    """Both GS2 branches. Restores the saddle geometry before each one."""
    origin = np.asarray(atoms.positions, dtype=float).copy()
    branches = {}
    for direction, label in ((0, "forward"), (1, "reverse")):
        atoms.set_positions(origin)
        branch = trace_irc(atoms, mode, direction=direction)
        endpoint = analyze_atoms(atoms)
        minimum = bool(
            branch["native_converged"]
            and endpoint["n_imaginary"] == 0
            and endpoint["max_force_eV_per_A"] is not None
            and endpoint["max_force_eV_per_A"] <= FMAX
            and endpoint["energy_eV"] < saddle_energy)
        rise = max(point - saddle_energy for point in branch["path_energies"]) if branch["path_energies"] else None
        branches[label] = {
            "native_converged": branch["native_converged"],
            "certified_minimum": minimum,
            "highest_path_energy_above_saddle_eV": rise,
            "outer_steps": branch["outer_steps"],
            "oracle_calls": branch["oracle_calls"],
            "endpoint_fmax": endpoint["max_force_eV_per_A"],
            "endpoint_n_imag": endpoint["n_imaginary"],
            "endpoint_energy_eV": endpoint["energy_eV"],
        }
    atoms.set_positions(origin)
    passed = all(
        branch["native_converged"] and branch["certified_minimum"]
        and branch["highest_path_energy_above_saddle_eV"] is not None
        and branch["highest_path_energy_above_saddle_eV"] <= 1e-8
        for branch in branches.values())
    return {"passed": passed, "method": "rgsaddle_gs2", "dx_sqrt_amu_A": 0.1,
            "max_steps": 500, "branches": branches}
