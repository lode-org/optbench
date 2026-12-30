"""Validate the Cartesian Hessian and trace both GS2 branches on the true surface.

A GS2 step places the pivot half a step down the gradient, then minimizes
on the mass-weighted sphere of half the step length around the pivot.
Each record contains the configuration passed to the native session.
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

ABI_MAJOR = 2
# ABI minor 35 distinguishes GS2 from the full sphere. Minor 74 defines
# the control fields through eigen_kind in rgsaddle_irc_config_t.
IRC_CONTROLS_MINOR = 74
IRC_TRACE_MINOR = 84
IRC_LAUNCH_MINOR = 85
GS2 = 0
MAX_ATOM = 2

class Version(ct.Structure):
    _fields_ = [("major", ct.c_uint32), ("minor", ct.c_uint32)]


DoublePointer = ct.POINTER(ct.c_double)


class SurfaceRequest(ct.Structure):
    _fields_ = [("version", Version), ("flags", ct.c_uint64),
                ("n_images", ct.c_int64), ("n_atoms", ct.c_int64),
                ("positions", DoublePointer), ("energies", DoublePointer),
                ("gradients", DoublePointer), ("image", ct.c_int64)]


class IrcConfig(ct.Structure):
    """rgsaddle_irc_config_t through the ABI 2.74 controls."""

    _fields_ = [("version", Version), ("flags", ct.c_uint64),
                ("dx", ct.c_double), ("force_tol", ct.c_double),
                ("force_gate", ct.c_int32), ("max_move", ct.c_double),
                ("max_inner", ct.c_int64), ("kind", ct.c_int32),
                ("direction", ct.c_int32), ("kick", ct.c_double),
                ("max_step", ct.c_double), ("min_step", ct.c_double),
                ("dr", ct.c_double), ("krylov_dim", ct.c_int64),
                ("eigen_kind", ct.c_int32)]


class Report(ct.Structure):
    _fields_ = [("version", Version), ("flags", ct.c_uint64),
                ("status", ct.c_int32), ("evaluations", ct.c_int32),
                ("max_force", ct.c_double), ("ci_index", ct.c_int64),
                ("iteration", ct.c_int64), ("curvature", ct.c_double),
                ("rotations", ct.c_int64)]


SurfaceCallback = ct.CFUNCTYPE(ct.c_int, ct.c_void_p, ct.POINTER(SurfaceRequest))
SampleCallback = ct.CFUNCTYPE(ct.c_int, ct.c_void_p, ct.c_int64, DoublePointer,
                              ct.c_double, ct.POINTER(Report))


def _library(path):
    lib = ct.CDLL(str(path))
    lib.rgsaddle_abi_version.argtypes = []
    lib.rgsaddle_abi_version.restype = ct.c_int
    major, minor = divmod(lib.rgsaddle_abi_version(), 1 << 16)
    if major != ABI_MAJOR or minor < IRC_TRACE_MINOR:
        raise RuntimeError(f"rgsaddle ABI {major}.{minor} cannot trace a branch. "
                           f"Use ABI {ABI_MAJOR}.{IRC_TRACE_MINOR} or newer in major {ABI_MAJOR}.")
    lib.rgsaddle_irc_create.argtypes = [
        ct.POINTER(IrcConfig), ct.c_int64, DoublePointer, DoublePointer, DoublePointer]
    lib.rgsaddle_irc_create.restype = ct.c_void_p
    lib.rgsaddle_irc_trace.argtypes = [
        ct.c_void_p, SurfaceCallback, ct.c_void_p, ct.c_int64, SampleCallback, ct.c_void_p]
    lib.rgsaddle_irc_trace.restype = ct.c_int
    lib.rgsaddle_irc_free.argtypes = [ct.c_void_p]
    lib.rgsaddle_irc_free.restype = None
    return lib, major, minor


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


def launch_shift(masses, forces, curvatures, modes, library, *, dx):
    """Return one Cartesian shift in Angstrom for both directions of a trace.

    Forces use eV/Angstrom. Each row of modes is a unit mass-weighted
    eigenvector paired with its signed curvature in eV/(amu Angstrom^2).
    dx is the length of the IRC kick in sqrt(amu) Angstrom.
    """
    m, f, k, v = (np.ascontiguousarray(a, dtype=np.float64)
                  for a in (masses, forces, curvatures, modes))
    if (m.ndim != 1 or not m.size or k.ndim != 1 or not 0 < k.size <= 3 * m.size
            or f.shape != (m.size, 3) or v.shape != (k.size, 3 * m.size)
            or not np.isfinite(dx) or dx <= 0):
        raise ValueError("invalid IRC launch geometry, spectrum, or kick")
    lib, major, minor = _library(library)
    if minor < IRC_LAUNCH_MINOR:
        raise RuntimeError(f"rgsaddle ABI {major}.{minor} cannot correct an IRC launch. "
                           f"Use ABI {ABI_MAJOR}.{IRC_LAUNCH_MINOR} or newer in major {ABI_MAJOR}.")
    shift = np.empty_like(f)
    compute = lib.rgsaddle_irc_launch_shift
    compute.argtypes = [ct.c_int64, ct.c_int64, DoublePointer, DoublePointer,
                        DoublePointer, DoublePointer, ct.c_double, DoublePointer]
    compute.restype = ct.c_int
    status = compute(m.size, k.size, *(a.ctypes.data_as(DoublePointer) for a in (m, f, k, v)),
                     dx, shift.ctypes.data_as(DoublePointer))
    if status:
        raise ValueError(f"rgsaddle rejected the IRC launch data (status {status})")
    if not np.isfinite(shift).all():
        raise ValueError("non-finite IRC launch shift")
    return shift


def trace_branch(surface, saddle, masses, mode, library, *, direction=0,
                 dx=0.1, force_tolerance=0.0514221, max_steps=500):
    """Trace GS2 and charge only the rows requested by the native walker."""

    x = np.ascontiguousarray(saddle, dtype=np.float64).reshape(-1)
    m = np.ascontiguousarray(masses, dtype=np.float64).reshape(-1)
    v = np.ascontiguousarray(mode, dtype=np.float64).reshape(-1)
    if (not isinstance(max_steps, int) or isinstance(max_steps, bool)
            or not m.size or x.size != 3 * m.size or v.size != x.size
            or not all(np.isfinite(a).all() for a in (x, m, v))
            or np.any(m <= 0) or np.linalg.norm(v) == 0
            or type(direction) is not int or direction not in (0, 1) or not 0 < max_steps < 1 << 63
            or not np.isfinite(dx) or dx <= 0
            or not np.isfinite(force_tolerance) or force_tolerance <= 0):
        raise ValueError("invalid IRC geometry, masses, mode, or controls")
    lib, major, minor = _library(library)
    config = IrcConfig(version=Version(ABI_MAJOR, IRC_CONTROLS_MINOR), dx=dx,
                       force_tol=force_tolerance, force_gate=MAX_ATOM,
                       max_inner=10, kind=GS2, direction=direction)
    controls = {"runtime_abi": [major, minor],
                "config_abi": [config.version.major, config.version.minor],
                "kind": config.kind, "direction": config.direction,
                "force_gate": config.force_gate, "max_inner": config.max_inner,
                "dx": config.dx, "force_tol": config.force_tol}
    calls = 0
    callback_errors = []
    # A GS2 corrector can visit trial points after the one it accepts.
    # Keep one step of answers keyed by the measured coordinate bits.
    measured = {}

    def evaluate(position):
        nonlocal calls
        calls += 1
        energy, gradient = surface(position.reshape(-1, 3))
        gradient = np.asarray(gradient, dtype=float).reshape(-1)
        if gradient.size != x.size or not np.isfinite(energy) or not np.isfinite(gradient).all():
            raise ValueError("non-finite or malformed true-surface result")
        measured[position.tobytes()] = (calls, float(energy), gradient.copy())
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
        except BaseException as error:
            callback_errors.append(("oracle", error))
            return -1

    path = []

    def sample(_user, count, coordinates, energy, report_pointer):
        try:
            if count != m.size or not coordinates or not report_pointer:
                raise ValueError("invalid IRC sample buffers")
            report = report_pointer.contents
            if ((report.version.major, report.version.minor) != (major, minor)
                    or report.status not in (0, 1) or len(path) >= max_steps
                    or (path and path[-1]["native_status"] == 1)):
                raise ValueError("invalid IRC step report")
            before = path[-1]["oracle_calls"] if path else 0
            if report.evaluations <= 0 or report.evaluations != calls - before:
                raise ValueError("IRC surface count mismatch")
            position = np.ctypeslib.as_array(coordinates, shape=(x.size,))
            force, arc = report.max_force, report.curvature
            if (not np.isfinite(position).all() or not np.isfinite([energy, force, arc]).all()
                    or force < 0 or arc < 0):
                raise ValueError("invalid IRC positions, energy, force or arc")
            key = position.tobytes()
            row = measured.get(key)
            if row is None or row[1].hex() != float(energy).hex():
                raise ValueError("IRC sample has no matching surface measurement")
            measured.clear()
            measured[key] = row
            path.append({"step": len(path) + 1, "positions_A": position.reshape(-1, 3).tolist(),
                         "energy_eV": energy, "max_force_eV_per_A": force,
                         "arc_sqrt_amu_A": arc, "native_status": int(report.status),
                         "oracle_calls": calls})
            return 0
        except BaseException as error:
            callback_errors.append(("sample", error))
            return -1

    native_surface = SurfaceCallback(callback)
    native_sample = SampleCallback(sample)
    session = lib.rgsaddle_irc_create(
        ct.byref(config), m.size, x.ctypes.data_as(DoublePointer),
        m.ctypes.data_as(DoublePointer), v.ctypes.data_as(DoublePointer))
    if not session:
        raise RuntimeError("rgsaddle IRC creation failed")
    try:
        status = lib.rgsaddle_irc_trace(session, native_surface, None, max_steps, native_sample, None)
        if callback_errors:
            where, cause = callback_errors[0]
            if not isinstance(cause, Exception):
                raise cause
            raise RuntimeError(f"IRC {where} failed: {cause}") from cause
        if status != 0:
            raise RuntimeError(f"rgsaddle IRC trace failed: {status}")
        if (not path or path[-1]["oracle_calls"] != calls
                or (len(path) != max_steps and path[-1]["native_status"] != 1)):
            raise RuntimeError("incomplete rgsaddle IRC trace")
        last = path[-1]
        (ordinal, _, gradient), = measured.values()
        return {"irc_config": controls, "positions_A": last["positions_A"],
                "terminal_oracle_call": ordinal,
                "forces_eV_per_A": (-gradient).reshape(-1, 3).tolist(),
                "energy_eV": last["energy_eV"], "max_force_eV_per_A": last["max_force_eV_per_A"],
                "native_converged": last["native_status"] == 1,
                "outer_steps": len(path), "oracle_calls": calls, "path": path}
    finally:
        lib.rgsaddle_irc_free(session)


def trace_irc(atoms, mode, *, direction: int, dx=0.1, max_steps=500):
    """Trace one branch and leave the atoms at its last accepted point."""
    def surface(position):
        atoms.set_positions(position)
        return atoms.get_potential_energy(), -np.asarray(atoms.get_forces())

    origin = atoms.positions.copy()
    try:
        branch = trace_branch(surface, origin, atoms.get_masses(), mode, LIBRARY,
                              direction=direction, dx=dx, force_tolerance=FMAX,
                              max_steps=max_steps)
        # A curvature probe may be the last oracle request on a converged branch.
        atoms.set_positions(np.asarray(branch["positions_A"]))
    except BaseException:
        atoms.set_positions(origin)
        raise
    return {
        **{name: branch[name] for name in ("irc_config", "energy_eV", "max_force_eV_per_A",
                                          "native_converged", "outer_steps", "oracle_calls")},
        "positions": np.asarray(branch["positions_A"]),
        "path_energies": [point["energy_eV"] for point in branch["path"]],
    }


def connect(atoms, mode, saddle_energy: float):
    """Both GS2 branches. Restores the saddle geometry before each one."""
    origin = np.asarray(atoms.positions, dtype=float).copy()
    branches = {}
    try:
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
                "irc_config": branch["irc_config"],
                "native_converged": branch["native_converged"],
                "certified_minimum": minimum,
                "highest_path_energy_above_saddle_eV": rise,
                "outer_steps": branch["outer_steps"],
                "oracle_calls": branch["oracle_calls"],
                "endpoint_fmax": endpoint["max_force_eV_per_A"],
                "endpoint_n_imag": endpoint["n_imaginary"],
                "endpoint_energy_eV": endpoint["energy_eV"],
            }
    finally:
        atoms.set_positions(origin)
    passed = all(
        branch["native_converged"] and branch["certified_minimum"]
        and branch["highest_path_energy_above_saddle_eV"] is not None
        and branch["highest_path_energy_above_saddle_eV"] <= 1e-8
        for branch in branches.values())
    return {"passed": passed, "method": "rgsaddle_gs2", "dx_sqrt_amu_A": 0.1,
            "max_steps": 500, "branches": branches}
