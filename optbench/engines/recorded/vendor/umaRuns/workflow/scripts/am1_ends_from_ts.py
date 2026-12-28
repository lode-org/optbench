#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy",
#   "readcon-chemfiles",
#   "scipy",
# ]
# ///
"""AM1-relax Baker 1996 TS ± lowest mode to two minima (2019-style ends)."""
from __future__ import annotations

import argparse
import ctypes
import json
from pathlib import Path

import numpy as np
import readcon as rc
from scipy.optimize import minimize

HARTREE_TO_EV = 27.211386245988
BOHR_TO_ANG = 0.529177210903


class MopacCParams(ctypes.Structure):
    _fields_ = [
        ("charge", ctypes.c_int),
        ("spin", ctypes.c_int),
        ("model", ctypes.c_int),
        ("tolerance", ctypes.c_double),
        ("max_time", ctypes.c_int),
    ]


class MopacCResult(ctypes.Structure):
    _fields_ = [
        ("ok", ctypes.c_int),
        ("energy_h", ctypes.c_double),
        ("message", ctypes.c_char * 512),
    ]


def load_engine(path: str):
    lib = ctypes.CDLL(path)
    fn = lib.mopacc_energy_gradient
    fn.restype = MopacCResult
    fn.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int),
        ctypes.c_void_p,
        ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_double),
    ]
    return fn


def read_xyz(path: Path):
    lines = path.read_text().splitlines()
    n = int(lines[0])
    zmap = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "Si": 14, "P": 15, "S": 16, "Cl": 17}
    z, pos, sym = [], [], []
    for ln in lines[2 : 2 + n]:
        p = ln.split()
        sym.append(p[0])
        z.append(zmap[p[0]])
        pos.extend([float(p[1]), float(p[2]), float(p[3])])
    return np.array(z, np.int32), np.array(pos, float), sym


def write_con(path: Path, title: str, sym, pos):
    mass = {
        "H": 1.008,
        "C": 12.011,
        "N": 14.007,
        "O": 15.999,
        "F": 18.998,
        "Si": 28.085,
        "P": 30.974,
        "S": 32.06,
        "Cl": 35.453,
    }
    xyz = pos.reshape(-1, 3)
    atoms = [
        rc.Atom(s, float(xyz[i, 0]), float(xyz[i, 1]), float(xyz[i, 2]),
                atom_id=i, mass=mass[s])
        for i, s in enumerate(sym)
    ]
    frame = rc.ConFrame(
        [0.0, 0.0, 0.0],
        [90.0, 90.0, 90.0],
        atoms,
        prebox_header=[title, "preBox_header_2"],
        postbox_header=["postBox_header_1", "postBox_header_2"],
    )
    # Ten decimals, as the endpoints have always been written.
    rc.write_con(str(path), [frame], precision=10)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--xyz", required=True)
    ap.add_argument("--engine", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--charge", type=int, default=0)
    ap.add_argument("--delta", type=float, default=0.40)
    args = ap.parse_args()
    energy_grad = load_engine(args.engine)
    z, x0, sym = read_xyz(Path(args.xyz))
    n = len(z)
    params = MopacCParams(args.charge, 0, 4, 1.0, 120)
    calls = {"n": 0}

    def eg(x):
        pos = np.ascontiguousarray(x, dtype=np.float64)
        g = np.zeros_like(pos)
        r = energy_grad(
            n,
            pos.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            z.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            ctypes.byref(params),
            ctypes.sizeof(params),
            g.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        calls["n"] += 1
        if not r.ok:
            raise RuntimeError(r.message.decode("utf-8", "replace"))
        # Hartree/Bohr -> eV/A for LBFGS in Angstrom
        g_eva = g * (HARTREE_TO_EV / BOHR_TO_ANG)
        return r.energy_h * HARTREE_TO_EV, g_eva

    e0, g0 = eg(x0)
    # one-sided FD Hessian along coords for lowest mode (cheap 3N extra)
    hess = np.zeros((3 * n, 3 * n))
    eps = 1e-3
    for i in range(3 * n):
        xp = x0.copy()
        xp[i] += eps
        _, gp = eg(xp)
        hess[:, i] = (gp - g0) / eps
    hess = 0.5 * (hess + hess.T)
    w, v = np.linalg.eigh(hess)
    mode = v[:, 0]
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    ends = {}
    for name, sign in (("reactant", -1.0), ("product", 1.0)):
        xinit = x0 + sign * args.delta * mode
        res = minimize(
            lambda x: eg(x)[0],
            xinit,
            jac=lambda x: eg(x)[1],
            method="L-BFGS-B",
            options={"gtol": 1e-4, "maxiter": 200},
        )
        write_con(out / f"{name}.con", f"AM1 LBFGS from Baker1996 TS {args.label} {name}", sym, res.x)
        ends[name] = {
            "ok": bool(res.success),
            "energy_eV": float(res.fun),
            "nfev": int(res.nfev),
            "fmax": float(np.max(np.abs(res.jac))) if res.jac is not None else None,
        }
    rec = {
        "label": args.label,
        "engine": "mopacc_am1_lbfgs_ends",
        "ts_energy_eV": float(e0),
        "lowest_hess_eval": float(w[0]),
        "oracle_calls": calls["n"],
        "ends": ends,
    }
    (out / "ends.json").write_text(json.dumps(rec, indent=2) + "\n")
    print(json.dumps(rec))
    return 0 if ends["reactant"]["ok"] and ends["product"]["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
