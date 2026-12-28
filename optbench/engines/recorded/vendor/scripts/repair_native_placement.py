#!/usr/bin/env python3
"""Bind owned processes in one Slurm job to its scheduler-supplied CPU mask."""
import argparse
import json
import os
from pathlib import Path
import socket


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--job-id", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if os.environ.get("SLURM_JOB_ID") != args.job_id:
        raise RuntimeError("repair must run inside the selected Slurm allocation")
    mask = os.sched_getaffinity(0)
    if not mask:
        raise RuntimeError("scheduler supplied an empty CPU mask")
    records = []
    for proc in sorted(Path("/proc").iterdir(), key=lambda p: int(p.name) if p.name.isdigit() else -1):
        if not proc.name.isdigit():
            continue
        try:
            if proc.stat().st_uid != os.getuid():
                continue
            environment = dict(item.split("=", 1) for item in
                               (proc / "environ").read_text().split("\0") if "=" in item)
            if environment.get("SLURM_JOB_ID") != args.job_id:
                continue
            before = {}
            after = {}
            for task in sorted((proc / "task").iterdir(), key=lambda p: int(p.name)):
                try:
                    tid = int(task.name)
                    before[task.name] = sorted(os.sched_getaffinity(tid))
                    os.sched_setaffinity(tid, mask)
                    after[task.name] = sorted(os.sched_getaffinity(tid))
                    if set(after[task.name]) != mask:
                        raise RuntimeError("process affinity differs from its allocation")
                except ProcessLookupError:
                    continue
            records.append({"pid": int(proc.name),
                            "command": (proc / "cmdline").read_text().split("\0"),
                            "before": before, "after": after})
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue
    report = {"host": socket.gethostname(), "job_id": args.job_id,
              "cpu_mask": sorted(mask), "processes": records}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"job_id": args.job_id, "cpu_mask": sorted(mask),
                      "processes": len(records)}))


if __name__ == "__main__":
    main()
