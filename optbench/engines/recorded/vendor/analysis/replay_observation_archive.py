#!/usr/bin/env python3
"""Replay a native observation-archive handoff without evaluating a potential."""

from __future__ import annotations

import argparse
import ctypes as ct
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def identity(kernel: Path) -> tuple[list[int], list[float]]:
    line = next(x for x in kernel.read_text().splitlines() if x.startswith("identity "))
    fields = line.split()
    if fields[:2] != ["identity", "v1"]:
        raise ValueError("archive replay requires the v1 seed identity")
    rows, columns = map(int, fields[6:8])
    numbers = [int(x) for x in fields[8 : 8 + rows * columns]]
    if not numbers or any(x < 1 for x in numbers):
        raise ValueError("invalid atomic numbers in the seed identity")
    box = [float(x) for x in fields[-9:]]
    return numbers, [box[0], box[4], box[8]]


class Archive:
    def __init__(self, library: ct.CDLL, path: Path, numbers: list[int], cell: list[float]):
        self.library = library
        self.natoms = len(numbers)
        self.handle = ct.c_size_t()
        z = (ct.c_uint32 * self.natoms)(*numbers)
        box = (ct.c_double * 3)(*cell)
        self.check(library.rkrdb_archive_open(os.fsencode(path), z, self.natoms, box, ct.byref(self.handle)))

    @staticmethod
    def check(status: int) -> None:
        if status != 0:
            raise RuntimeError(f"native archive returned status {status}")

    def rows(self) -> list[tuple[tuple[float, ...], tuple[float, ...], float]]:
        self.check(self.library.rkrdb_archive_flush(self.handle))
        count = ct.c_uint64()
        self.check(self.library.rkrdb_archive_count(self.handle, ct.byref(count)))
        result = []
        for index in range(count.value):
            positions = (ct.c_double * (3 * self.natoms))()
            forces = (ct.c_double * (3 * self.natoms))()
            energy = ct.c_double()
            self.check(self.library.rkrdb_archive_fetch(
                self.handle, index, positions, forces, self.natoms, ct.byref(energy)
            ))
            result.append((tuple(positions), tuple(forces), energy.value))
        return result

    def append(self, row: tuple[tuple[float, ...], tuple[float, ...], float]) -> None:
        positions = (ct.c_double * (3 * self.natoms))(*row[0])
        forces = (ct.c_double * (3 * self.natoms))(*row[1])
        self.check(self.library.rkrdb_archive_append(self.handle, positions, forces, row[2]))

    def close(self) -> None:
        self.check(self.library.rkrdb_archive_close(self.handle))


def load_library(path: Path) -> ct.CDLL:
    library = ct.CDLL(str(path.resolve()))
    signatures = {
        "open": [ct.c_char_p, ct.POINTER(ct.c_uint32), ct.c_uint32, ct.POINTER(ct.c_double), ct.POINTER(ct.c_size_t)],
        "flush": [ct.c_size_t],
        "count": [ct.c_size_t, ct.POINTER(ct.c_uint64)],
        "dropped": [ct.c_size_t, ct.POINTER(ct.c_uint64)],
        "fetch": [ct.c_size_t, ct.c_uint64, ct.POINTER(ct.c_double), ct.POINTER(ct.c_double), ct.c_uint32, ct.POINTER(ct.c_double)],
        "append": [ct.c_size_t, ct.POINTER(ct.c_double), ct.POINTER(ct.c_double), ct.c_double],
        "close": [ct.c_size_t],
    }
    for name, arguments in signatures.items():
        function = getattr(library, "rkrdb_archive_" + name)
        function.argtypes = arguments
        function.restype = ct.c_int
    return library


def worker(args: argparse.Namespace) -> None:
    library = load_library(args.library)
    numbers, cell = identity(args.kernel)
    for iteration in range(args.iterations):
        started = time.monotonic()
        print(json.dumps({"iteration": iteration, "status": "started"}), flush=True)
        with tempfile.TemporaryDirectory(prefix="gpr-archive-replay-", dir="/tmp") as temporary:
            root = Path(temporary)
            shutil.copytree(args.archive / "observations.rdb", root / "observations.rdb")
            source = Archive(library, root, numbers, cell)
            try:
                rows = source.rows()
                if not rows:
                    raise RuntimeError("source archive contains no committed observations")
                target = Archive(library, root / "training", numbers, cell)
                try:
                    for row in rows:
                        target.append(row)
                    recovered = target.rows()
                    dropped = ct.c_uint64()
                    target.check(library.rkrdb_archive_dropped(target.handle, ct.byref(dropped)))
                    if dropped.value or recovered != rows:
                        raise AssertionError(f"archive round trip differs: input={len(rows)}, output={len(recovered)}, dropped={dropped.value}")
                finally:
                    target.close()
                reopened = Archive(library, root / "training", numbers, cell)
                try:
                    if reopened.rows() != rows:
                        raise AssertionError("closed training archive does not preserve its observations")
                finally:
                    reopened.close()
            finally:
                source.close()
        print(json.dumps({"iteration": iteration, "status": "passed", "rows": len(rows),
                          "seconds": time.monotonic() - started}), flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--kernel", type=Path, required=True)
    parser.add_argument("--iterations", type=int, default=32)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--worker", action="store_true")
    args = parser.parse_args()
    if args.iterations < 1:
        parser.error("--iterations must be positive")
    if args.worker:
        worker(args)
        return
    files = sorted(x for x in args.archive.rglob("*") if x.is_file())
    inputs = {str(x.relative_to(args.archive)): digest(x) for x in files}
    started = time.monotonic()
    result = subprocess.run([sys.executable, __file__, *sys.argv[1:], "--worker"],
                            text=True, capture_output=True)
    unchanged = all(digest(x) == inputs[str(x.relative_to(args.archive))] for x in files)
    records = [json.loads(line) for line in result.stdout.splitlines() if line.startswith("{")]
    report = {
        "library": str(args.library), "library_sha256": digest(args.library),
        "archive": str(args.archive), "input_sha256": inputs,
        "kernel_sha256": digest(args.kernel), "script_sha256": digest(Path(__file__)),
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"), "oracle_calls": 0,
        "iterations": args.iterations, "returncode": result.returncode,
        "source_unchanged": unchanged, "seconds": time.monotonic() - started,
        "records": records,
        "passed": result.returncode == 0 and unchanged and
                  sum(x["status"] == "passed" for x in records) == args.iterations,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.with_suffix(".log").write_text(result.stdout + result.stderr)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k not in ("records", "input_sha256")}))
    if not report["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
