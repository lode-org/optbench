#!/usr/bin/env python3
"""Capture bounded native search stacks inside an existing Slurm allocation."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import socket
import subprocess
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--job-id", required=True)
    parser.add_argument("--program", choices=("gprn", "gprd"), default="gprd")
    parser.add_argument("--debugger", default="gdb")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if os.environ.get("SLURM_JOB_ID") != args.job_id:
        raise RuntimeError("stack capture must run inside the selected allocation")
    target = args.case_directory.resolve(strict=True)
    args.output.mkdir(parents=True, exist_ok=False)
    records = []
    for proc in sorted(Path("/proc").iterdir()):
        if not proc.name.isdigit():
            continue
        try:
            if proc.stat().st_uid != os.getuid():
                continue
            if (proc / "comm").read_text().strip() != args.program:
                continue
            if (proc / "cwd").resolve(strict=True) != target:
                continue
            executable = (proc / "exe").resolve(strict=True)
            process_stat = (proc / "stat").read_text()
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue
        command = [args.debugger, "-nx", "-nh", "--batch",
                   "-ex", "set debuginfod enabled off",
                   "-ex", "set auto-solib-add off",
                   "-ex", "set print frame-arguments none",
                   "-ex", "set print entry-values no",
                   "-ex", "attach " + proc.name,
                   "-ex", "sharedlibrary libgpr_optim",
                   "-ex", "thread apply all bt 16", "-ex", "detach"]
        started = time.monotonic()
        try:
            result = subprocess.run(command, capture_output=True, text=True,
                                    timeout=20, check=False)
            returncode, stdout, stderr = result.returncode, result.stdout, result.stderr
        except subprocess.TimeoutExpired as error:
            returncode = 124
            stdout = (error.stdout or b"").decode(errors="replace")
            stderr = (error.stderr or b"").decode(errors="replace")
        record = {
            "pid": int(proc.name), "executable": str(executable),
            "executable_sha256": hashlib.file_digest(executable.open("rb"), "sha256").hexdigest(),
            "process_stat": process_stat, "process_maps": (proc / "maps").read_text(),
            "returncode": returncode,
            "wall_seconds": time.monotonic() - started,
            "stdout": stdout, "stderr": stderr,
        }
        records.append(record)
        (args.output / (proc.name + ".json")).write_text(json.dumps(record, indent=2) + "\n")
    report = {"host": socket.gethostname(), "slurm_job_id": args.job_id,
              "case_directory": str(target), "program": args.program, "oracle_calls": 0,
              "runner_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "records": records}
    (args.output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"host": report["host"], "processes": len(records),
                      "returncodes": [r["returncode"] for r in records]}))
    if not records or any(r["returncode"] for r in records):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
