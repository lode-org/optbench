#!/usr/bin/env -S uv run --script
# SPDX-License-Identifier: MIT
# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=2.0"]
# ///
"""AM1 energy+gradient for standalone DL-FIND via mopacc.

Reads coords_xtbin.xyz (Angstrom). Writes xtb-style energy and
gradient files (Hartree, Hartree/Bohr) so the 2021 GPR snapshot
can use the same OpenMOPAC SCF as gprd.
"""
from __future__ import annotations

import ctypes
import os
import sys
from pathlib import Path

import numpy as np

MODELS = {"AM1": 4, "PM7": 0, "PM6": 3, "RM1": 5}


class MopacCParams(ctypes.Structure):
    _fields_ = [
        ("charge", ctypes.c_int),
        ("spin", ctypes.c_int),
        ("model", ctypes.c_int),
        ("tolerance", ctypes.c_double),
        ("max_time", ctypes.c_int),
        ("epsilon", ctypes.c_double),
        ("solver", ctypes.c_int),
    ]


class MopacCResult(ctypes.Structure):
    _fields_ = [
        ("ok", ctypes.c_int),
        ("energy_h", ctypes.c_double),
        ("dipole_debye", ctypes.c_double * 3),
        ("stress_gpa", ctypes.c_double * 6),
        ("message", ctypes.c_char * 512),
    ]


def load_mopacc() -> ctypes.CDLL:
    path = os.environ.get("MOPACC_LIBRARY", "libmopacc.so")
    lib = ctypes.CDLL(path)
    lib.mopacc_energy_gradient.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int),
        ctypes.c_void_p,
        ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.mopacc_energy_gradient.restype = MopacCResult
    return lib


def read_xyz(path: Path) -> tuple[list[int], np.ndarray]:
    lines = path.read_text().splitlines()
    n = int(lines[0].split()[0])
    z: list[int] = []
    pos = np.zeros((n, 3), dtype=np.float64)
    table = {
        "H": 1, "He": 2, "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7,
        "O": 8, "F": 9, "Ne": 10, "Na": 11, "Mg": 12, "Al": 13,
        "Si": 14, "P": 15, "S": 16, "Cl": 17, "Ar": 18,
    }
    for i, line in enumerate(lines[2 : 2 + n]):
        parts = line.split()
        z.append(table[parts[0]])
        pos[i] = [float(x) for x in parts[1:4]]
    return z, pos


def main() -> int:
    xyz = Path(sys.argv[1] if len(sys.argv) > 1 else "coords_xtbin.xyz")
    z, pos = read_xyz(xyz)
    n = len(z)
    lib = load_mopacc()
    params = MopacCParams(
        charge=int(os.environ.get("MOPACC_CHARGE", "0")),
        spin=int(os.environ.get("MOPACC_SPIN", "0")),
        model=MODELS.get(os.environ.get("MOPACC_MODEL", "AM1"), 4),
        tolerance=1.0,
        max_time=3600,
        epsilon=1.0,
        solver=0,
    )
    grad = np.zeros(n * 3, dtype=np.float64)
    res = lib.mopacc_energy_gradient(
        n,
        pos.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        (ctypes.c_int * n)(*z),
        ctypes.byref(params),
        ctypes.sizeof(params),
        grad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    if not res.ok:
        print(res.message.decode("utf-8", "replace"), file=sys.stderr)
        return 1
    Path("energy").write_text(f"$energy\n  1  {res.energy_h:.16e}\n$end\n")
    lines = ["$grad", "  cycle =      1"]
    for i in range(n):
        gx, gy, gz = grad[3 * i : 3 * i + 3]
        lines.append(f"  {gx:22.14e} {gy:22.14e} {gz:22.14e}")
    lines.append("$end")
    Path("gradient").write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
