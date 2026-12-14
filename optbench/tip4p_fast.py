"""Native TIP4P kernel.

The shared library is built with the fastpot flags. ``evaluate`` uses
that library when the build succeeds and every energy and gradient on
the check set matches ``optbench.tip4p.tip4p``. Any other case uses the
Python function. ``OPTBENCH_TIP4P_FAST=0`` keeps the Python function.
"""

from __future__ import annotations

import ctypes
import hashlib
import json
import os
import tarfile
import tempfile
import threading
import tomllib
from pathlib import Path

import numpy as np

from optbench.fastpot import _compile, _stamp
from optbench.tip4p import reference_sites, tip4p

_SOURCE = Path(__file__).resolve().parent / "native" / "tip4p_fast.c"
_LIB: ctypes.CDLL | None | bool = None
_AGREES: bool | None = None
_LOCK = threading.Lock()
_MAX_MOLECULES = 64


def use_kernel() -> bool:
    """True when the native kernel is allowed to run."""
    return os.environ.get("OPTBENCH_TIP4P_FAST") != "0"


def source_sha256() -> str:
    """SHA-256 of the C source, or an empty string when the file is absent."""
    if not _SOURCE.is_file():
        return ""
    return hashlib.sha256(_SOURCE.read_bytes()).hexdigest()


def _library_path() -> Path:
    from optbench.fastpot import _build_dir

    return _build_dir() / f"tip4p-{_stamp(_SOURCE)}.so"


def library() -> ctypes.CDLL | None:
    """The loaded kernel, or ``None`` when it cannot be built."""
    global _LIB
    if not use_kernel():
        return None
    if _LIB is False:
        return None
    if isinstance(_LIB, ctypes.CDLL):
        return _LIB
    if not _SOURCE.is_file():
        _LIB = False
        return None
    dest = _library_path()
    if not dest.is_file() and not _compile(_SOURCE, dest, ["-fPIC", "-shared"]):
        _LIB = False
        return None
    loaded = ctypes.CDLL(str(dest))
    loaded.tip4p_fast.argtypes = [
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    loaded.tip4p_fast.restype = None
    refs = np.ascontiguousarray(reference_sites(), dtype=np.float64).reshape(-1)
    loaded.refs = refs
    _LIB = loaded
    return loaded


def _call(loaded: ctypes.CDLL, coords: np.ndarray) -> tuple[float, np.ndarray]:
    flat = np.ascontiguousarray(np.asarray(coords, dtype=np.float64).reshape(-1))
    count = flat.size // 6
    energy = ctypes.c_double()
    gradient = np.empty(count * 6, dtype=np.float64)
    refs = loaded.refs
    loaded.tip4p_fast(
        refs.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        int(count),
        ctypes.byref(energy),
        gradient.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    return float(energy.value), gradient


def _match(loaded: ctypes.CDLL, coords: np.ndarray) -> bool:
    energy, gradient = tip4p(coords)
    got_energy, got_gradient = _call(loaded, coords)
    gradient = np.asarray(gradient, dtype=np.float64).reshape(-1)
    return energy == got_energy and np.array_equal(gradient, got_gradient)


def _prepare(block: np.ndarray) -> np.ndarray:
    """Block centres-then-rotations become interleaved rows with negated rotations."""
    values = np.array(np.asarray(block, dtype=np.float64).reshape(-1), copy=True)
    values[values.size // 2 :] *= -1.0
    count = values.size // 6
    centres = values[: 3 * count].reshape(count, 3)
    axes = values[3 * count :].reshape(count, 3)
    return np.concatenate([centres, axes], axis=1).reshape(-1)


def _read_aa(text: str) -> np.ndarray:
    values = [float(part) for line in text.splitlines() for part in line.split()]
    coords = np.asarray(values, dtype=np.float64)
    if coords.size == 0 or coords.size % 6 != 0:
        raise ValueError("angle-axis file is not 6 numbers per body")
    return coords


def _archive_samples() -> list[np.ndarray]:
    root = Path(__file__).resolve().parents[1]
    problem_path = root / "problems" / "globalopt" / "tip4p20.toml"
    manifest = root / "inputs" / "manifest.jsonl"
    if not problem_path.is_file() or not manifest.is_file():
        return []
    problem = tomllib.loads(problem_path.read_text(encoding="utf-8"))
    archive_path = str((problem.get("input") or {}).get("archive_path") or "")
    stored = ""
    for line in manifest.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        if row.get("path") == archive_path:
            stored = str(row.get("stored") or "")
            break
    archive = root / stored if stored else None
    if archive is None or not archive.is_file():
        return []
    found: list[tuple[int, Path]] = []
    with tempfile.TemporaryDirectory(prefix="tip4p-check-") as scratch:
        dest = Path(scratch)
        with tarfile.open(archive) as packed:
            packed.extractall(dest, filter="data")
        for path in dest.rglob("*.aa"):
            if path.is_file() and path.stem.isdigit():
                found.append((int(path.stem), path))
        found.sort()
        rows = [_prepare(_read_aa(path.read_text(encoding="utf-8", errors="replace"))) for _index, path in found[:25]]
    return rows


def _random_samples() -> list[np.ndarray]:
    rng = np.random.default_rng(20261018)
    rows = []
    for _index in range(40):
        coords = rng.normal(scale=3.0, size=(20, 6))
        coords[:, 3:] *= 0.4
        block = np.concatenate([coords[:, :3].reshape(-1), coords[:, 3:].reshape(-1)])
        rows.append(_prepare(block))
    return rows


def _extra_samples() -> list[np.ndarray]:
    one = np.array([0.2, -0.4, 0.1, 0.3, 0.2, -0.5], dtype=np.float64)
    small = np.zeros((2, 6), dtype=np.float64)
    small[1, 0] = 3.0
    small[0, 3] = 1.0e-12
    small[1, 4] = 1.0e-10
    wide = np.array(
        [
            [0.0, 0.0, 0.0, 0.4, -0.2, 0.7],
            [4.0, 1.0, -0.5, -0.3, 0.5, 0.1],
        ],
        dtype=np.float64,
    )
    return [one, small.reshape(-1), wide.reshape(-1)]


def _samples() -> list[np.ndarray]:
    return [*_archive_samples(), *_random_samples(), *_extra_samples()]


def _run_check() -> bool:
    loaded = library()
    if loaded is None:
        return False
    samples = _samples()
    if len(samples) < 40:
        return False
    return all(_match(loaded, coords) for coords in samples)


def agrees() -> bool:
    """True when the native kernel matches the Python potential on the check set."""
    global _AGREES
    if not use_kernel():
        return False
    if _AGREES is not None:
        return _AGREES
    with _LOCK:
        if _AGREES is not None:
            return _AGREES
        try:
            _AGREES = _run_check()
        except Exception:
            _AGREES = False
        return _AGREES


def record_fields() -> dict[str, str]:
    """NumPy version, kernel SHA-256, and which evaluator a tip4p start used."""
    return {
        "numpy": np.__version__,
        "kernel_sha256": source_sha256(),
        "evaluator": "tip4p_fast" if agrees() else "python",
    }


def evaluate(coords) -> tuple[float, np.ndarray]:
    """Energy and gradient of one rigid TIP4P geometry.

    The coordinate layout matches ``optbench.tip4p.tip4p``.
    """
    flat = np.ascontiguousarray(np.asarray(coords, dtype=np.float64).reshape(-1))
    count = flat.size // 6
    if count < 1 or count > _MAX_MOLECULES or flat.size != count * 6 or not agrees():
        return tip4p(coords)
    loaded = library()
    if loaded is None:
        return tip4p(coords)
    return _call(loaded, flat)
