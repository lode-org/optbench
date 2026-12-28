#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "ase>=3.23",
#   "numpy",
#   "torch",
#   "fairchem-core",
# ]
#
# [[tool.uv.index]]
# name = "pytorch-cpu"
# url = "https://download.pytorch.org/whl/cpu"
# explicit = true
#
# [tool.uv.sources]
# torch = { index = "pytorch-cpu" }
# ///
# SPDX-License-Identifier: MIT
"""UMA energy and gradient for one DL-FIND dlf_get_gradient call.

DL-FIND shells out on every gradient. Loading UMA per call would dominate
the clock, so one process loads the model and the per-call command is a
client. The wire format is the xtb energy and gradient files this
snapshot already reads (Hartree, Hartree/Bohr).
"""
from __future__ import annotations

import argparse
import json
import os
import socket
import sys
import traceback
from pathlib import Path

import numpy as np


def read_xyz(path: Path):
    from ase import Atoms

    lines = path.read_text().splitlines()
    n = int(lines[0].split()[0])
    symbols = []
    positions = []
    for line in lines[2 : 2 + n]:
        parts = line.split()
        symbols.append(parts[0])
        positions.append([float(x) for x in parts[1:4]])
    return Atoms(symbols=symbols, positions=positions)


def bind(atoms, charge: int, spin: int) -> None:
    atoms.info.update({"charge": charge, "spin": spin})
    charges = atoms.get_initial_charges()
    charges[0] = charge
    moments = atoms.get_initial_magnetic_moments()
    moments[0] = spin - 1
    atoms.set_initial_charges(charges)
    atoms.set_initial_magnetic_moments(moments)


def write_xtb(energy_path: Path, gradient_path: Path, energy_h: float, grad) -> None:
    energy_path.write_text(f"$energy\n  1  {energy_h:.16e}\n$end\n")
    lines = ["$grad", "  cycle =      1"]
    for row in grad:
        lines.append(f"  {row[0]:22.14e} {row[1]:22.14e} {row[2]:22.14e}")
    lines.append("$end")
    gradient_path.write_text("\n".join(lines) + "\n")


def evaluate(calc, xyz: Path, charge: int, spin: int):
    from ase.units import Bohr, Hartree

    atoms = read_xyz(xyz)
    bind(atoms, charge, spin)
    atoms.calc = calc
    energy_h = float(atoms.get_potential_energy()) / Hartree
    # F is eV/Angstrom. DL-FIND wants dE/dx in Hartree/Bohr.
    grad = -atoms.get_forces() * (Bohr / Hartree)
    return energy_h, np.asarray(grad, dtype=float)


def serve(args: argparse.Namespace) -> int:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from public_gp_runtime import oracle_calls, uma_oracle

    calc = uma_oracle(args.model, args.task_name)
    sock_path = Path(args.socket)
    if sock_path.exists():
        sock_path.unlink()
    server = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
    server.bind(str(sock_path))
    server.listen(4)
    Path(args.ready).write_text("ready\n")
    counter = Path(args.counter)
    counter.write_text("0\n")
    try:
        while True:
            conn, _addr = server.accept()
            with conn:
                raw = b""
                while b"\n" not in raw:
                    chunk = conn.recv(4096)
                    if not chunk:
                        break
                    raw += chunk
                line = raw.decode().strip()
                if line == "STOP":
                    conn.sendall(b"OK\n")
                    break
                try:
                    kind, xyz_s, energy_s, gradient_s = line.split()
                    if kind != "GRAD":
                        raise ValueError(line)
                    energy_h, grad = evaluate(
                        calc, Path(xyz_s), args.charge, args.spin
                    )
                    write_xtb(Path(energy_s), Path(gradient_s), energy_h, grad)
                    calls = oracle_calls(calc)
                    counter.write_text(f"{calls}\n")
                    conn.sendall(f"OK {calls}\n".encode())
                except Exception as exc:
                    traceback.print_exc()
                    conn.sendall(f"ERR {type(exc).__name__}: {exc}\n".encode())
    finally:
        server.close()
        calls = oracle_calls(calc)
        Path(args.summary).write_text(
            json.dumps(
                {
                    "calls_server": calls,
                    "model": args.model,
                    "task_name": args.task_name,
                    "charge": args.charge,
                    "spin": args.spin,
                },
                indent=2,
            )
            + "\n"
        )
    return 0


def client(args: argparse.Namespace) -> int:
    xyz = Path(args.xyz).resolve()
    energy = xyz.with_name("energy")
    gradient = xyz.with_name("gradient")
    for path in (energy, gradient):
        if path.exists():
            path.unlink()
    sock = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
    sock.settimeout(args.timeout)
    sock.connect(args.socket)
    message = f"GRAD {xyz} {energy} {gradient}\n"
    sock.sendall(message.encode())
    raw = b""
    while b"\n" not in raw:
        chunk = sock.recv(4096)
        if not chunk:
            break
        raw += chunk
    reply = raw.decode().strip()
    if not reply.startswith("OK"):
        print(reply, file=sys.stderr)
        return 1
    if not energy.is_file() or not gradient.is_file():
        print("server returned OK without energy and gradient files", file=sys.stderr)
        return 1
    return 0


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--serve", action="store_true")
    parser.add_argument("--socket", default=os.environ.get("DLFIND_UMA_SOCK", ""))
    parser.add_argument("--model", default=os.environ.get("DLFIND_UMA_MODEL", "uma-s-1p1"))
    parser.add_argument("--task-name", default=os.environ.get("DLFIND_UMA_TASK", "omol"))
    parser.add_argument("--charge", type=int, default=int(os.environ.get("DLFIND_CHARGE", "0")))
    parser.add_argument("--spin", type=int, default=int(os.environ.get("DLFIND_SPIN", "1")))
    parser.add_argument("--ready", default="")
    parser.add_argument("--counter", default="")
    parser.add_argument("--summary", default="")
    parser.add_argument("--timeout", type=float, default=600.0)
    parser.add_argument("--grad", action="store_true")
    parser.add_argument("--hess", action="store_true")
    parser.add_argument("xyz", nargs="?")
    args, _unknown = parser.parse_known_args()
    if args.serve:
        if not args.socket or not args.ready or not args.counter or not args.summary:
            raise SystemExit("serve needs --socket --ready --counter --summary")
        return serve(args)
    if not args.xyz:
        raise SystemExit("client needs the xyz path DL-FIND passes")
    if not args.socket:
        raise SystemExit("DLFIND_UMA_SOCK is not set")
    return client(args)


if __name__ == "__main__":
    raise SystemExit(main())
