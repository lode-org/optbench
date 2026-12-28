"""Shared stop, seed, timing and index-one rules for the competitor arms.

The Snakefile Sella arm (``sella_mid`` in ``baker24_uma.yaml`` and
``birkholz_uma.yaml``) starts at the Cartesian midpoint of the endpoints,
calls ``Sella(..., order=1, internal=True).run(fmax=...)``, and certifies
the result with ``native_saddle_accepted``. This module keeps that
decision and the dimer displacement already used next to that arm.

The request states the force threshold as 0.0514 eV/A. The stored Sella
configuration value is 0.0514221 eV/A. These runs use 0.0514 eV/A.
"""
from __future__ import annotations

import ctypes
import os
import signal
import time
from pathlib import Path

import numpy as np

FMAX_EV_A = 0.0514
WALL_S = 600
SEEDS = (1, 2, 3, 4, 5, 6)
DISPLACEMENT_A = 0.01
START_DISPLACEMENT_A = 0.01
FREQUENCY_TOLERANCE_CM = 50.0
# Gaussian width of the displacement the ML-FSM dimer refiner applies.
DISPLACEMENT_SIGMA_A = START_DISPLACEMENT_A

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"


_BLAS_SETTERS = (
    "openblas_set_num_threads",
    "openblas_set_num_threads_local",
    "scipy_openblas_set_num_threads64_",
    "scipy_goto_set_num_threads64_",
    "mkl_set_num_threads",
    "bli_thread_set_num_threads",
    "omp_set_num_threads",
)
_BLAS_GETTERS = (
    "openblas_get_num_threads",
    "scipy_openblas_get_num_threads64_",
    "mkl_get_max_threads",
    "bli_thread_get_num_threads",
)
_BLAS_LIBRARY_MARKS = ("blas", "mkl", "blis", "gomp", "iomp", "libomp")


def _loaded_math_libraries():
    maps = Path("/proc/self/maps")
    if not maps.is_file():
        return
    mode = getattr(os, "RTLD_NOLOAD", 0) | ctypes.RTLD_GLOBAL
    seen: set[str] = set()
    for line in maps.read_text().splitlines():
        parts = line.split(maxsplit=5)
        if len(parts) < 6:
            continue
        path = parts[5].strip()
        if not path.startswith("/") or path in seen:
            continue
        name = Path(path).name.lower()
        if ".so" not in name or not any(mark in name for mark in _BLAS_LIBRARY_MARKS):
            continue
        seen.add(path)
        try:
            yield ctypes.CDLL(path, mode=mode)
        except OSError:
            continue


def _load_scipy_linalg() -> None:
    """Load SciPy's LAPACK before an OpenBLAS pool is resized.

    SciPy 1.18's divide-and-conquer SVD allocates its workspace from
    the pool size it sees when the bindings load. Resizing a pool that
    is already running, and loading those bindings afterwards, makes
    the next decomposition ask for a workspace it cannot allocate.
    Sella stops in that decomposition, before any force call.
    """
    try:
        import scipy.linalg  # noqa: F401
    except ImportError:
        return


def _limit_loaded_blas(threads: int) -> None:
    _load_scipy_linalg()
    for library in _loaded_math_libraries():
        for name in _BLAS_SETTERS:
            setter = getattr(library, name, None)
            if setter is None:
                continue
            setter.argtypes = [ctypes.c_int]
            setter.restype = None
            setter(int(threads))


def _blas_pool_sizes() -> tuple[int, ...]:
    sizes = []
    for library in _loaded_math_libraries():
        for name in _BLAS_GETTERS:
            getter = getattr(library, name, None)
            if getter is None:
                continue
            getter.argtypes = []
            getter.restype = ctypes.c_int
            sizes.append(int(getter()))
    return tuple(sizes)


def pin_one_thread() -> None:
    """One BLAS/OpenMP thread, matching the Snakefile cell environment.

    OpenBLAS reads the thread count when its library loads.
    A pool that already exists is resized through that library.
    That resize, before torch has run a product, crashes the next
    AOTI energy call. The product runs first. The pool still ends at
    one thread.
    """
    for name in (
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        os.environ[name] = "1"
    try:
        import torch
    except ImportError:
        _limit_loaded_blas(1)
        return
    # Inter-op threads are fixed before any product. A pool that already
    # exists cannot be resized; that is left as it is rather than crashing.
    if torch.get_num_interop_threads() != 1:
        try:
            torch.set_num_interop_threads(1)
        except RuntimeError:
            pass
    torch.mm(torch.ones(2, 2), torch.ones(2, 2))
    torch.set_num_threads(1)
    _limit_loaded_blas(1)


class ForceDeadline:
    """Stop on the next force call once the wall budget is spent.

    SIGALRM is not delivered while a library sits inside a long sequence of
    tensor evaluations. The calculator checks this clock on every call.
    """

    def __init__(self):
        self.t0 = None
        self.limit = float(WALL_S)

    def arm(self, seconds: float | None = None):
        self.t0 = time.monotonic()
        self.limit = float(WALL_S if seconds is None else seconds)

    def disarm(self):
        self.t0 = None

    def check(self):
        if self.t0 is not None and time.monotonic() - self.t0 >= self.limit:
            raise TimeoutError("search wall budget exhausted")


force_deadline = ForceDeadline()


class WallBudget:
    """SIGALRM cap around the in-process search, as ``run_reference_cell`` does.

    ``alarm=False`` keeps only ``force_deadline``. The caller must then check
    it on every step, because nothing interrupts the search.
    The wall check uses the monotonic clock. The interval timer is ITIMER_REAL.
    """

    def __init__(self, seconds: float = WALL_S, alarm: bool = True):
        self.seconds = float(seconds)
        if self.seconds <= 0.0:
            raise ValueError("wall budget must be positive")
        self.alarm = bool(alarm)
        self.elapsed = None
        self.elapsed_realtime = None

    def __enter__(self):
        self.started = time.monotonic()
        self.started_realtime = time.time()
        force_deadline.arm(self.seconds)
        if self.alarm:
            self._previous = signal.signal(signal.SIGALRM, self._raise)
            # A library that catches TimeoutError would consume a one-shot alarm.
            # The interval raises again on the next second.
            signal.setitimer(signal.ITIMER_REAL, self.seconds, 1.0)
        return self

    def __exit__(self, exc_type, exc, tb):
        if self.alarm:
            signal.setitimer(signal.ITIMER_REAL, 0.0, 0.0)
            signal.signal(signal.SIGALRM, self._previous)
        force_deadline.disarm()
        self.elapsed = time.monotonic() - self.started
        self.elapsed_realtime = time.time() - self.started_realtime
        return False

    @staticmethod
    def _raise(_signum, _frame):
        raise TimeoutError("search wall budget exhausted")


def seeded_displacement(shape, seed: int) -> np.ndarray:
    """The seeded start displacement of 0.01 A per Cartesian component.

    Arms whose library exposes no seed add this vector to the midpoint.
    """
    return np.random.default_rng(int(seed)).normal(0.0, DISPLACEMENT_SIGMA_A, size=shape)


def midpoint(reactant, product):
    atoms = reactant.copy()
    atoms.set_positions(
        0.5 * (reactant.get_positions() + product.get_positions()),
        apply_constraint=False,
    )
    return atoms


LEDGER_ENV = "OPTBENCH_FORCE_LEDGER"


def record_calls(count: int) -> None:
    """Write the completed harness calls where the OptBench parent can read them."""
    name = os.environ.get(LEDGER_ENV, "")
    if not name:
        return
    path = Path(name)
    temporary = path.with_suffix(".tmp")
    temporary.write_text(f"{int(count)}\n", encoding="utf-8")
    temporary.replace(path)


class CountingCalculator:
    """Count ``calculate`` calls. The last result stays available.

    ``n_calls`` moves before the calculator runs, so it also counts a call
    that raised. ``n_returned`` moves after it.
    """

    def __init__(self, base):
        from ase.calculators.calculator import Calculator, all_changes

        outer = self

        class Counting(Calculator):
            implemented_properties = ["energy", "forces"]

            def __init__(self):
                # ASE treats Calculator(parameters=...) as a parameter file.
                super().__init__()
                self.use_cache = True
                self.n_calls = 0
                self.n_returned = 0

            def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
                force_deadline.check()
                super().calculate(atoms, properties, system_changes)
                self.n_calls += 1
                base.calculate(atoms, properties, system_changes)
                self.results = dict(base.results)
                self.n_returned += 1
                record_calls(self.n_returned)

            def __deepcopy__(self, memo):
                # geomeTRIC copies the chain, and Engine.__deepcopy__ is commented out.
                # Later NEB steps must keep incrementing this counter.
                memo[id(self)] = self
                return self

            def __copy__(self):
                return self

        self.calc = Counting()
        self._outer = outer

    @property
    def n_calls(self) -> int:
        return self.calc.n_calls

    @property
    def n_returned(self) -> int:
        return self.calc.n_returned


def atomic_fmax(forces) -> float:
    forces = np.asarray(forces, dtype=float).reshape(-1, 3)
    return float(np.linalg.norm(forces, axis=1).max())


def _rigid_basis(positions: np.ndarray, masses: np.ndarray) -> np.ndarray:
    """Mass-weighted translation and rotation vectors, orthonormal columns."""
    positions = np.asarray(positions, dtype=float)
    masses = np.asarray(masses, dtype=float)
    n = len(masses)
    center = np.average(positions, axis=0, weights=masses)
    shifted = positions - center
    columns = []
    for axis in range(3):
        vector = np.zeros(3 * n)
        vector[axis::3] = np.sqrt(masses)
        columns.append(vector)
    for axis in range(3):
        vector = np.zeros(3 * n)
        unit = np.zeros(3)
        unit[axis] = 1.0
        for i in range(n):
            vector[3 * i:3 * i + 3] = np.sqrt(masses[i]) * np.cross(unit, shifted[i])
        if np.linalg.norm(vector) > 1e-10:
            columns.append(vector)
    matrix = np.column_stack(columns)
    basis, triangular = np.linalg.qr(matrix)
    rank = int(np.sum(np.abs(np.diag(triangular)) > 1e-8))
    return basis[:, :rank]


def hessian_and_frequencies(atoms, displacement: float = DISPLACEMENT_A):
    """Central-difference energy Hessian and vibrational frequencies in cm^-1.

    Rigid modes are removed before the spectrum is counted, which is the
    projection ``validate_baseline_saddle`` describes. ``scripts/validate_saddle.py``
    is not in this checkout or the Zenodo payload, so this is that procedure
    implemented here and then handed to ``native_saddle_accepted``.
    """
    from ase import units

    positions = atoms.get_positions().copy()
    n = len(atoms)
    size = 3 * n
    hessian = np.zeros((size, size))
    for coordinate in range(size):
        atom, axis = divmod(coordinate, 3)
        samples = []
        for sign in (1.0, -1.0):
            trial = positions.copy()
            trial[atom, axis] += sign * displacement
            atoms.set_positions(trial, apply_constraint=False)
            samples.append(np.asarray(atoms.get_forces(), dtype=float).reshape(-1))
        hessian[:, coordinate] = -(samples[0] - samples[1]) / (2.0 * displacement)
    atoms.set_positions(positions, apply_constraint=False)
    hessian = 0.5 * (hessian + hessian.T)
    masses = np.asarray(atoms.get_masses(), dtype=float)
    weights = np.repeat(masses, 3) ** -0.5
    weighted = hessian * weights[:, None] * weights[None, :]
    rigid = _rigid_basis(positions, masses)
    _left, singular, right = np.linalg.svd(rigid.T, full_matrices=True)
    rank = int(np.sum(singular > 1e-8))
    vibrational = right[rank:].T
    curvatures = np.linalg.eigvalsh(vibrational.T @ weighted @ vibrational)
    conversion = units._hbar * units.m / np.sqrt(units._e * units._amu)
    frequencies = np.sign(curvatures) * np.sqrt(np.abs(curvatures)) * conversion / units.invcm
    return hessian, frequencies, int(rigid.shape[1])


def classify_frequencies(frequencies, tolerance: float = FREQUENCY_TOLERANCE_CM):
    frequencies = np.asarray(frequencies, dtype=float)
    imaginary = int(np.sum(frequencies <= -tolerance))
    unresolved = int(np.sum(np.abs(frequencies) < tolerance))
    return imaginary, unresolved


def index_one_report(atoms):
    """Finite-difference index used by the existing acceptance rule."""
    _hessian, frequencies, n_rigid = hessian_and_frequencies(atoms)
    imaginary, unresolved = classify_frequencies(frequencies)
    forces = np.asarray(atoms.get_forces(), dtype=float).reshape(-1, 3)
    energy = float(atoms.get_potential_energy())
    return {
        "max_force_eV_per_A": atomic_fmax(forces),
        "force_l2_eV_per_A": float(np.linalg.norm(forces)),
        "n_imaginary": imaginary,
        "n_unresolved_vibrational_modes": unresolved,
        "n_zero_modes_filtered_out": n_rigid,
        "is_first_order_saddle": imaginary == 1 and unresolved == 0,
        "energy_eV": energy,
        "frequencies_cm_inv": [float(value) for value in frequencies],
    }


def campaign_accepted(panel: str, report: dict, optimizer_stopped: bool) -> bool:
    """``native_saddle_accepted`` with the paper's max-atomic-force norm."""
    from optbench.engines.molecular.acceptance import native_saddle_accepted

    record = {
        "case": {"set": panel},
        "converged": bool(optimizer_stopped),
        "settings": {
            "force_tolerance": FMAX_EV_A,
            "force_norm": "max_force_on_atom",
            "reference_energy_rule": "diagnostic",
        },
        "validation": report,
        "identity": {},
    }
    return bool(native_saddle_accepted(record))
