#!/usr/bin/env python3
"""Record Linux CPU affinity for owned native searches in one allocation node."""
import argparse
import json
import os
from pathlib import Path
import socket


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repro", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = args.repro.resolve()
    records = []
    for proc in sorted(Path("/proc").iterdir()):
        if not proc.name.isdigit():
            continue
        try:
            if proc.stat().st_uid != os.getuid():
                continue
            if (proc / "comm").read_text().strip() not in ("gprn", "gprd"):
                continue
            cwd = (proc / "cwd").resolve(strict=True)
            if root not in cwd.parents:
                continue
            environment = dict(item.split("=", 1) for item in
                               (proc / "environ").read_text().split("\0")
                               if "=" in item)
            threads = {task.name: sorted(os.sched_getaffinity(int(task.name)))
                       for task in (proc / "task").iterdir()}
            records.append({"pid": int(proc.name), "cwd": str(cwd),
                            "executable": str((proc / "exe").resolve()),
                            "job_id": environment.get("SLURM_JOB_ID"),
                            "array_task": environment.get("SLURM_ARRAY_TASK_ID"),
                            "threads": threads,
                            "status": (proc / "status").read_text(),
                            "cgroup": (proc / "cgroup").read_text()})
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue
    report = {"host": socket.gethostname(),
              "inspection_job": os.environ.get("SLURM_JOB_ID"),
              "inspection_affinity": sorted(os.sched_getaffinity(0)),
              "records": records}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    for item in records:
        masks = sorted({tuple(mask) for mask in item["threads"].values()})
        print(json.dumps({"pid": item["pid"], "job_id": item["job_id"],
                          "case": item["cwd"], "thread_masks": masks}))
    if not records:
        raise SystemExit("no native searches found")


if __name__ == "__main__":
    main()
