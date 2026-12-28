#!/usr/bin/env python3
"""Run one gprn sample from an archived 0.5.0 argv and append its record.

The code revision is the variant pin passed by the workflow. On one rank the
process is bound with taskset to the first N cores of this process's CPU
affinity, which is 0..N-1 on a dedicated machine and the cores Slurm assigned
when the job is cgrouped.
"""

from __future__ import annotations

import argparse
import csv
import fcntl
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path

DROP_FLAGS = {
    "--mlflow-store",
    "--mlflow-experiment",
    "--mlflow-run-name",
    "--mlflow-tag",
}
NUM = r"([-+0-9.eE]+|nan|inf)"

RUN_FIELDS = [
    "code_revision",
    "host",
    "system",
    "cell_set",
    "cell",
    "config",
    "round",
    "order_index",
    "slot",
    "aa_role",
    "ranks",
    "linalg_threads",
    "linalg_mode",
    "cores",
    "max_wall_seconds",
    "returncode",
    "stop_reason",
    "process_wall_s",
    "max_rss_kib",
    "max_rss_mib",
    "calls_to_convergence",
    "calls_with_validation",
    "converged",
    "certified",
    "true_force_eV_A",
    "barrier_eV",
    "refits",
    "search_s",
    "oracle_s",
    "gp_host_s",
    "factor_s",
    "solve_s",
    "communication_s",
    "outer_lines",
    "variance_s",
    "refit_s",
    "cholesky_phase_s",
    "objective_s",
    "inner_s",
    "certificate_s",
    "predict_s",
    "other_s",
    "irc_s",
    "band_con_sha256",
    "irc_record_sha256",
]


def grab(pattern: str, text: str, cast=float, default=None):
    match = re.search(pattern, text, re.M)
    return cast(match.group(1)) if match else default


def sha256_file(path: Path) -> str:
    if not path.is_file():
        return ""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def archived_argv(zenodo: Path, cell_set: str, cell: str) -> list[str]:
    path = (
        zenodo
        / "results"
        / f"gpridge-0.5.0-{cell_set}-r1"
        / cell_set
        / cell
        / "band"
        / "gprn.argv.json"
    )
    argv = json.loads(path.read_text())
    start = next(i for i, item in enumerate(argv) if item == "gprn" or item.endswith("/gprn")) + 1
    return argv[start:]


def build_flags(
    zenodo: Path,
    cell_set: str,
    cell: str,
    threads: int,
    mode: str,
    max_wall_seconds: str,
    out_dir: Path,
) -> list[str]:
    raw = archived_argv(zenodo, cell_set, cell)
    overrides = {
        "--converged-force": "0.0514221",
        "--gp-observation-archive": "off",
        "--max-wall-seconds": str(max_wall_seconds),
        "--irc-certificate": "true",
        "--kernel-threads": "1",
        "--linalg-threads": str(threads),
        "--linalg-mode": mode,
    }
    pairs: list[tuple[str, str]] = []
    i = 0
    while i < len(raw):
        flag = raw[i]
        if not flag.startswith("--"):
            raise ValueError(f"unexpected token {flag!r} in {cell_set}/{cell}")
        value = raw[i + 1]
        i += 2
        if flag in DROP_FLAGS:
            continue
        if "/data/" in value:
            value = str(zenodo / "data" / value.split("/data/", 1)[1])
        pairs.append((flag, value))

    seen = {flag for flag, _ in pairs}
    rewritten: list[tuple[str, str]] = []
    for flag, value in pairs:
        if flag in overrides:
            value = overrides[flag]
        elif flag == "--output":
            value = str(out_dir / "band.h5")
        elif flag == "--write-con":
            value = str(out_dir / "band.con")
        elif flag == "--oracle-stencil":
            value = str(out_dir / "oracle-stencil.json")
        rewritten.append((flag, value))
    for flag, value in overrides.items():
        if flag not in seen:
            rewritten.append((flag, value))
    for flag, value in rewritten:
        if (
            flag not in ("--output", "--write-con", "--oracle-stencil")
            and Path(value).is_absolute()
            and not Path(value).exists()
        ):
            raise FileNotFoundError(f"{flag} {value}")
    return [token for pair in rewritten for token in pair]


def parse_stop_reason(text: str, rc: int) -> str:
    if "wall-clock limit reached" in text or "Converged: no (wall-clock limit)" in text:
        return "wall_clock_limit"
    if "Converged: no (index)" in text:
        return "index_refused"
    if re.search(r"^Converged: yes\b", text, re.M):
        return "converged"
    if re.search(r"^Converged: no\b", text, re.M):
        return "not_converged"
    return "ok" if rc == 0 else f"rc_{rc}"


def parse_metrics(text: str, out_dir: Path, rc: int, wall_s: float, max_rss_kib: int, meta: dict) -> dict:
    row = {
        "code_revision": meta["code_revision"],
        "host": meta["host"],
        "system": meta["system"],
        "cell_set": meta["cell_set"],
        "cell": meta["cell"],
        "config": meta["config"],
        "round": meta["round"],
        "order_index": meta["order_index"],
        "slot": meta["slot"],
        "aa_role": meta["aa_role"],
        "ranks": meta["ranks"],
        "linalg_threads": meta["linalg_threads"],
        "linalg_mode": meta["linalg_mode"],
        "cores": meta["cores"],
        "max_wall_seconds": meta["max_wall_seconds"],
        "returncode": rc,
        "stop_reason": parse_stop_reason(text, rc),
        "process_wall_s": round(wall_s, 6),
        "max_rss_kib": max_rss_kib,
        "max_rss_mib": round(max_rss_kib / 1024.0, 3),
    }
    row["calls_to_convergence"] = grab(r"^Oracle calls \(to convergence\): (\d+)", text, int)
    row["calls_with_validation"] = grab(r"^Oracle calls \(with validation\): (\d+)", text, int)
    row["converged"] = grab(r"^Converged: (\w+)", text, str)
    row["certified"] = grab(r"^Certified: (\w+)", text, str)
    row["true_force_eV_A"] = grab(rf"^True force \(eV/A\): {NUM}", text)
    row["barrier_eV"] = grab(rf"^Barrier energy \(eV\): {NUM}", text)
    row["refits"] = grab(r"^GP hyperparameter refits: (\d+)", text, int)
    row["search_s"] = grab(rf"^Search time: {NUM}s", text)
    row["oracle_s"] = grab(rf"^Oracle time: {NUM}s", text)
    row["gp_host_s"] = grab(rf"GP/host time: {NUM}s", text)
    row["factor_s"] = grab(rf"^GP kernel times: factor {NUM}s", text)
    row["solve_s"] = grab(rf"^GP kernel times: factor \S+ solve {NUM}s", text)
    row["communication_s"] = grab(rf"^communication_seconds={NUM}", text)
    row["irc_s"] = grab(rf"^IRC time: {NUM}s", text)

    final_var = grab(rf"\(variance {NUM}s across", text, default=0.0)
    final_chol = grab(rf"\(cholesky {NUM}s\)", text, default=0.0)
    sums: dict[str, float] = defaultdict(float)
    outers = 0
    for line in re.findall(r"^\[gp_oie\] .*pt_inner=.*$", text, re.M):
        outers += 1
        for key, value in re.findall(r" (pt_\w+)=" + NUM, line):
            sums[key] += float(value)
    row["outer_lines"] = outers
    row["variance_s"] = round(sums["pt_var"] + (final_var or 0.0), 9)
    row["refit_s"] = round(sums["pt_refit"], 9)
    row["cholesky_phase_s"] = round(sums["pt_chol"] + (final_chol or 0.0), 9)
    row["objective_s"] = round(sums["pt_obj"], 9)
    row["inner_s"] = round(sums["pt_inner"], 9)
    row["certificate_s"] = round(sums["pt_cert"], 9)
    row["predict_s"] = round(sums["pt_pred"], 9)
    if row["search_s"] is not None and row["oracle_s"] is not None and row["factor_s"] is not None and row["solve_s"] is not None:
        row["other_s"] = round(row["search_s"] - row["oracle_s"] - row["factor_s"] - row["solve_s"], 9)
    else:
        row["other_s"] = None
    row["band_con_sha256"] = sha256_file(out_dir / "band.con")
    row["irc_record_sha256"] = sha256_file(out_dir / "irc_certificate.txt")
    return row


# One scheduled sample. A Slurm retry of that job rewrites this row.
# config and linalg_threads are the configuration and the thread count;
# round is the repetition. This campaign has no RNG seed. system, cell and
# ranks keep the three cells apart: they share config names and rounds.
SAMPLE_KEY = (
    "system",
    "cell",
    "config",
    "linalg_threads",
    "ranks",
    "round",
)


def sample_key(row: dict) -> tuple[str, ...]:
    return tuple("" if row.get(field) is None else str(row.get(field)) for field in SAMPLE_KEY)


def read_run_rows(csv_path: Path) -> list[dict]:
    """Rows of a runs.csv, with the header and every row width checked.

    csv.DictReader silently accepts a wrong header, fills missing trailing
    fields with None and parks extra fields under a None key. A truncated or
    overlong line must instead stop the append with the file and line, not
    be skipped into a corrupt replacement row.
    """
    with csv_path.open(newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader, None)
        if header is None:
            return []
        if header != RUN_FIELDS:
            raise ValueError(
                f"{csv_path}:1: header does not match the {len(RUN_FIELDS)} "
                f"expected columns {RUN_FIELDS!r}: {header!r}"
            )
        rows: list[dict] = []
        for record in reader:
            if len(record) != len(RUN_FIELDS):
                raise ValueError(
                    f"{csv_path}:{reader.line_num}: expected {len(RUN_FIELDS)} "
                    f"fields, found {len(record)}: {record!r}"
                )
            rows.append(dict(zip(RUN_FIELDS, record)))
        return rows


def append_csv_row(csv_path: Path, row: dict) -> None:
    """Write one sample, replacing an earlier row for that same sample.

    Slurm can retry a job after ``runs.csv`` already has its row, and a
    lingering step of the first attempt can still be appending when the retry
    finishes. The read-modify-write therefore runs under an exclusive flock
    on a ``runs.csv.lock`` sidecar, and the new contents go to a unique
    temporary file in the same directory that is fsynced and then atomically
    renamed over ``runs.csv``. The sample is the cell, config, thread count,
    rank count and round.
    """
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    fresh = {field: row.get(field, "") for field in RUN_FIELDS}
    identity = sample_key(fresh)
    lock_path = csv_path.with_name(csv_path.name + ".lock")
    with lock_path.open("a") as lock_handle:
        fcntl.flock(lock_handle.fileno(), fcntl.LOCK_EX)
        try:
            existing = read_run_rows(csv_path) if csv_path.exists() else []
            kept: list[dict] = []
            replaced = False
            for item in existing:
                if sample_key(item) == identity:
                    if not replaced:
                        kept.append(fresh)
                        replaced = True
                    continue
                kept.append({field: item.get(field, "") for field in RUN_FIELDS})
            if not replaced:
                kept.append(fresh)
            fd, temporary = tempfile.mkstemp(
                dir=csv_path.parent, prefix=csv_path.name + ".", suffix=".tmp"
            )
            try:
                with os.fdopen(fd, "w", newline="") as handle:
                    writer = csv.DictWriter(handle, fieldnames=RUN_FIELDS, lineterminator="\n")
                    writer.writeheader()
                    writer.writerows(kept)
                    handle.flush()
                    os.fsync(handle.fileno())
                os.replace(temporary, csv_path)
            except Exception:
                Path(temporary).unlink(missing_ok=True)
                raise
        finally:
            fcntl.flock(lock_handle.fileno(), fcntl.LOCK_UN)


def build_schedule(spec: dict) -> list[dict]:
    """Interleaved rounds: odd rounds follow the slot list, even rounds reverse it."""
    rounds = int(spec["rounds"])
    ranks = int(spec.get("ranks", 1))
    slots = list(spec["slots"])
    cells = list(spec["cells"])
    if rounds < 1 or ranks < 1 or not slots or not cells:
        raise ValueError("slate_thread_scaling needs rounds, ranks, slots and cells")
    schedule = []
    for cell_spec in cells:
        system = str(cell_spec["system"])
        cell_set = str(cell_spec["cell_set"])
        cell = str(cell_spec["cell"])
        order_index = 0
        for round_idx in range(1, rounds + 1):
            round_slots = slots if (round_idx % 2 == 1) else list(reversed(slots))
            for slot_spec in round_slots:
                schedule.append(
                    {
                        "system": system,
                        "cell_set": cell_set,
                        "cell": cell,
                        "cfg": str(slot_spec["config"]),
                        "slot": str(slot_spec["slot"]),
                        "threads": int(slot_spec["threads"]),
                        "aa_role": str(slot_spec["aa_role"]),
                        "ranks": ranks,
                        "trial": round_idx,
                        "order_index": order_index,
                    }
                )
                order_index += 1
    return schedule


def taskset_cpu_list(threads: int, allowed) -> str:
    """CPU list for taskset: the first ``threads`` ids of the process affinity.

    A contiguous range is written the way the dedicated-host runs were launched
    (``0`` or ``0-7``). Any other set is a comma list.
    """
    if threads < 1:
        raise ValueError("linalg threads must be a positive integer")
    cpus = sorted(int(cpu) for cpu in allowed)
    if len(cpus) < threads:
        raise RuntimeError(
            f"need {threads} cores in the process affinity, found {len(cpus)}"
        )
    chosen = cpus[:threads]
    if chosen == list(range(chosen[0], chosen[0] + len(chosen))):
        if len(chosen) == 1:
            return str(chosen[0])
        return f"{chosen[0]}-{chosen[-1]}"
    return ",".join(str(cpu) for cpu in chosen)


def verify_shell_thread_pins() -> None:
    for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "TORCH_NUM_THREADS"):
        val = os.environ.get(var)
        if val != "1":
            raise RuntimeError(f"shell environment must pin {var}=1 before running (got {val!r})")
    # libgomp reads these at startup. With OMP_NUM_THREADS=1 it keeps a single
    # place, and a later omp_set_num_threads() stays on that one core.
    for forbidden in ("OMP_PROC_BIND", "OMP_PLACES"):
        if os.environ.get(forbidden):
            raise RuntimeError(
                f"{forbidden} must be unset so dynamic omp_set_num_threads() teams span all taskset cores"
            )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gprn", type=Path, required=True)
    parser.add_argument("--zenodo", type=Path, required=True)
    parser.add_argument("--system", required=True)
    parser.add_argument("--config-id", required=True)
    parser.add_argument("--cell-set", required=True, choices=("baker", "birkholz"))
    parser.add_argument("--cell", required=True)
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--mode", required=True, choices=("library", "reproducible"))
    parser.add_argument("--round", type=int, required=True)
    parser.add_argument("--order-index", type=int, required=True)
    parser.add_argument("--slot", required=True)
    parser.add_argument("--aa-role", required=True)
    parser.add_argument("--max-wall-seconds", required=True)
    parser.add_argument("--host", required=True)
    parser.add_argument("--code-revision", required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--run-json", type=Path, required=True)
    parser.add_argument("--append-csv", type=Path, default=None)
    args = parser.parse_args()

    verify_shell_thread_pins()

    gprn = args.gprn.resolve(strict=True)
    zenodo = args.zenodo.resolve(strict=True)
    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    log_path = args.log.resolve()
    json_path = args.run_json.resolve()
    log_path.parent.mkdir(parents=True, exist_ok=True)
    json_path.parent.mkdir(parents=True, exist_ok=True)

    flags = build_flags(
        zenodo=zenodo,
        cell_set=args.cell_set,
        cell=args.cell,
        threads=args.threads,
        mode=args.mode,
        max_wall_seconds=str(args.max_wall_seconds),
        out_dir=out_dir,
    )

    if not args.host.strip():
        parser.error("pass --host with the machine name for this run")
    if not re.fullmatch(r"[0-9a-f]{40}", args.code_revision):
        parser.error("code-revision must be the 40-hex variant pin")

    if args.ranks == 1:
        cpu_list = taskset_cpu_list(args.threads, os.sched_getaffinity(0))
        cmd = ["setarch", "-R", "taskset", "-c", cpu_list, str(gprn), *flags]
    else:
        cmd = [
            "mpirun",
            "--nooversubscribe",
            "-np",
            str(args.ranks),
            "--bind-to",
            "core",
            "--map-by",
            f"slot:PE={args.threads}",
            str(gprn),
            *flags,
        ]

    meta = {
        "code_revision": args.code_revision,
        "host": args.host,
        "system": args.system,
        "cell_set": args.cell_set,
        "cell": args.cell,
        "config": args.config_id,
        "round": args.round,
        "order_index": args.order_index,
        "slot": args.slot,
        "aa_role": args.aa_role,
        "ranks": args.ranks,
        "linalg_threads": args.threads,
        "linalg_mode": args.mode,
        "cores": args.ranks * args.threads,
        "max_wall_seconds": float(args.max_wall_seconds),
    }

    t0 = time.monotonic()
    with log_path.open("w") as log_file:
        proc = subprocess.Popen(cmd, cwd=out_dir, stdout=log_file, stderr=subprocess.STDOUT)
        _, status, rusage = os.wait4(proc.pid, 0)
    wall_s = time.monotonic() - t0
    rc = os.waitstatus_to_exitcode(status)

    text = log_path.read_text(errors="replace")
    if (out_dir / "gprn.log") != log_path:
        shutil.copy2(log_path, out_dir / "gprn.log")

    row = parse_metrics(text, out_dir, rc, wall_s, int(rusage.ru_maxrss), meta)
    json_path.write_text(json.dumps(row, indent=2) + "\n")
    if args.append_csv is not None:
        append_csv_row(args.append_csv.resolve(), row)

    print(
        f"{args.cell_set}/{args.cell} round={args.round} slot={args.slot} "
        f"threads={args.threads} rc={rc} wall={wall_s:.2f}s "
        f"factor={row['factor_s']} solve={row['solve_s']} rss={row['max_rss_kib']}KiB",
        flush=True,
    )
    return 0 if rc in (0, 2) else rc


if __name__ == "__main__":
    sys.exit(main())
