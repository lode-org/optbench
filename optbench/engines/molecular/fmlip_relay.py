"""ASE socket relay started by Wales OPTIM.

``ase_interface.f90`` runs ``SOFTWAREWALES_ROOT/pysocket/fmlip_relay.py``.
The wire format is ``mlip_client.f90``: little-endian int32 headers and
float64 coordinates. OPTIM remains the optimizer. This process only
returns energy and forces.
"""

from __future__ import annotations

import argparse
import os
import signal
import socket
import struct
import sys
import threading
from pathlib import Path

# Same names as optbench.engines.molecular.subprocess_budget.THREAD_NAMES. This file is copied
# beside OPTIM and does not import the molecular package.
for _thread_name in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_thread_name] = "1"

import numpy as np

MSG_COMPUTE = 1
MSG_QUIT = 2
MSG_PING = 3
STATUS_OK = 0
STATUS_ERR = 1
_ENDIAN = "<" if sys.byteorder == "little" else ">"


def _recv_exact(conn: socket.socket, nbytes: int, *, frame: bool) -> bytes:
    parts = bytearray()
    while len(parts) < nbytes:
        try:
            chunk = conn.recv(nbytes - len(parts))
        except TimeoutError:
            # The one-second poll applies before a frame starts.
            # Bytes already promised by a COMPUTE header stay on this read.
            if not frame and not parts:
                raise
            if not _ancestor_alive():
                raise ConnectionError("OPTIM exited during a COMPUTE frame")
            continue
        if not chunk:
            raise ConnectionError("OPTIM closed the relay socket")
        parts += chunk
    return bytes(parts)


def _ancestor_alive() -> bool:
    """False once the OPTIM process that spawned the shell has exited.

    The direct protocol test does not set ``OPTBENCH_RELAY_WATCH``.
    """
    if os.environ.get("OPTBENCH_RELAY_WATCH") != "1":
        return True
    try:
        parent = os.getppid()
        text = Path(f"/proc/{parent}/status").read_text()
    except OSError:
        return False
    grandparent = None
    for line in text.splitlines():
        if line.startswith("PPid:"):
            grandparent = int(line.split()[1])
            break
    if grandparent is None or grandparent <= 1:
        return False
    return Path(f"/proc/{grandparent}").exists()


def _radial(positions: np.ndarray) -> tuple[float, np.ndarray]:
    """Analytical surfaces for the OPTIM socket check.

    Two atoms use the H2 radial saddle. Three atoms put that same
    one-dimensional saddle on the middle atom so a band can have a
    component perpendicular to the force.
    """
    if not np.isfinite(positions).all():
        raise RuntimeError("radial backend received a non-finite geometry")
    forces = np.zeros_like(positions)
    if len(positions) == 3:
        value = float(positions[1, 0] - 0.74)
        forces[1, 0] = -(4.0 * value**3 - 2.0 * value)
        return float(value**4 - value * value), forces
    if len(positions) != 2:
        raise RuntimeError("radial backend expects two or three atoms")
    delta = positions[1] - positions[0]
    radius = float(np.linalg.norm(delta))
    if radius == 0.0:
        raise RuntimeError("radial backend received a zero bond")
    value = radius - 0.74
    derivative = 4.0 * value**3 - 2.0 * value
    force = derivative * delta / radius
    forces[0] = force
    forces[1] = -force
    return float(value**4 - value * value), forces


class _Uma:
    def __init__(self, model: str):
        self.model = Path(model)
        self.calc = None
        self.charge = None
        self.spin = None

    def evaluate(self, positions, numbers, charge: int, spin: int):
        from ase import Atoms
        from ase.data import chemical_symbols

        from optbench.engines.molecular.potential import UmaPackageCalculator

        if self.calc is None:
            self.calc = UmaPackageCalculator(self.model, int(charge), int(spin))
            self.charge = int(charge)
            self.spin = int(spin)
        elif int(charge) != self.charge or int(spin) != self.spin:
            raise RuntimeError("OPTIM changed charge or spin during the search")
        symbols = [chemical_symbols[int(number)] for number in numbers]
        atoms = Atoms(
            symbols=symbols,
            positions=np.asarray(positions, dtype=float),
            cell=[0.0, 0.0, 0.0],
            pbc=[False, False, False],
        )
        atoms.info.update({"charge": int(charge), "spin": int(spin)})
        atoms.calc = self.calc
        energy = float(atoms.get_potential_energy())
        forces = np.asarray(atoms.get_forces(), dtype=float)
        return energy, forces


def _evaluate(backend, uma, positions, numbers, charge: int, spin: int):
    if backend == "radial":
        return _radial(positions)
    if backend == "uma":
        return uma.evaluate(positions, numbers, charge, spin)
    raise RuntimeError(f"unknown relay backend {backend}")


def serve(argv: list[str] | None = None) -> int:
    """Speak one OPTIM session. Print ``READY <port>`` on stdout."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, required=True)
    parser.add_argument("--backend", required=True, choices=("uma", "radial"))
    parser.add_argument("--model", required=True)
    parser.add_argument("--device", required=True)
    parser.add_argument("--e-to-ev", type=float, required=True)
    parser.add_argument("--l-to-ang", type=float, required=True)
    args = parser.parse_args(argv)
    if args.device != "cpu":
        raise RuntimeError("the molecular relay evaluates on cpu")
    if args.e_to_ev == 0.0 or args.l_to_ang == 0.0:
        raise RuntimeError("ASE unit scales must be nonzero")
    uma = _Uma(args.model) if args.backend == "uma" else None
    calls = 0
    ledger_name = os.environ.get("OPTBENCH_ORACLE_LEDGER", "")
    ledger = Path(ledger_name) if ledger_name else None

    def _save_calls() -> None:
        # A SIGKILL can land mid-write, so the count is swapped in whole.
        if ledger is None:
            return
        partial = ledger.with_name(ledger.name + ".partial")
        partial.write_text(f"{calls}\n")
        os.replace(partial, ledger)

    _save_calls()

    def _report_calls() -> None:
        print(f"oracle_calls {calls}", file=sys.stderr, flush=True)

    def _on_term(_signum, _frame):
        _report_calls()
        raise SystemExit(0)

    if threading.current_thread() is threading.main_thread():
        signal.signal(signal.SIGTERM, _on_term)
    server = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    server.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
    server.bind(("127.0.0.1", 0 if args.port == 0 else args.port))
    server.listen(1)
    port = server.getsockname()[1]
    print(f"READY {port}", flush=True)
    conn, _peer = server.accept()
    conn.settimeout(1.0)
    try:
        while True:
            if not _ancestor_alive():
                break
            try:
                header = _recv_exact(conn, 4, frame=False)
            except TimeoutError:
                continue
            except ConnectionError:
                break
            (kind,) = struct.unpack(_ENDIAN + "i", header)
            if kind == MSG_QUIT:
                break
            if kind == MSG_PING:
                conn.sendall(struct.pack(_ENDIAN + "i", STATUS_OK))
                continue
            if kind != MSG_COMPUTE:
                conn.sendall(struct.pack(_ENDIAN + "i", STATUS_ERR))
                break
            try:
                (natoms,) = struct.unpack(_ENDIAN + "i", _recv_exact(conn, 4, frame=True))
                if natoms < 1:
                    conn.sendall(struct.pack(_ENDIAN + "i", STATUS_ERR))
                    break
                numbers = struct.unpack(
                    _ENDIAN + f"{natoms}i", _recv_exact(conn, 4 * natoms, frame=True)
                )
                flat = struct.unpack(
                    _ENDIAN + f"{3 * natoms}d", _recv_exact(conn, 8 * 3 * natoms, frame=True)
                )
                _recv_exact(conn, 8 * 9, frame=True)
                _recv_exact(conn, 4 * 3, frame=True)
                (stress_flag,) = struct.unpack(_ENDIAN + "i", _recv_exact(conn, 4, frame=True))
                (charge,) = struct.unpack(_ENDIAN + "i", _recv_exact(conn, 4, frame=True))
                (spin,) = struct.unpack(_ENDIAN + "i", _recv_exact(conn, 4, frame=True))
            except ConnectionError:
                break
            del stress_flag
            positions = np.asarray(flat, dtype=float).reshape(natoms, 3) * args.l_to_ang
            try:
                energy, forces = _evaluate(
                    args.backend, uma, positions, numbers, int(charge), int(spin)
                )
            except (ImportError, LookupError, OSError, RuntimeError, ValueError) as exc:
                print(f"relay_error {type(exc).__name__}: {exc}", file=sys.stderr)
                conn.sendall(struct.pack(_ENDIAN + "i", STATUS_ERR))
                return 1
            calls += 1
            _save_calls()
            energy_out = float(energy) / args.e_to_ev
            forces_out = np.asarray(forces, dtype=float) * args.l_to_ang / args.e_to_ev
            payload = struct.pack(_ENDIAN + "i", STATUS_OK)
            payload += struct.pack(_ENDIAN + "d", energy_out)
            payload += struct.pack(_ENDIAN + f"{forces_out.size}d", *forces_out.reshape(-1))
            payload += struct.pack(_ENDIAN + "9d", *([0.0] * 9))
            conn.sendall(payload)
    finally:
        _report_calls()
        conn.close()
        server.close()
    return 0


def main() -> int:
    return serve()


if __name__ == "__main__":
    raise SystemExit(main())
