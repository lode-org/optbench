#!/usr/bin/env python3
"""Run one native campaign cell inside the Slurm job that owns it.

Snakemake calls this once per cell from a job it submitted. The campaign
inputs were frozen earlier by `launch_native_campaign.py --prepare-only`
and recorded in plan.json, so a cell job needs only the plan and a label.

Single-node cells run from node-local scratch when --scratch-root exists: its
directory is staged there, the run writes locally, and the result is copied
back at a capped bandwidth before the scratch directory is removed. Cells
spanning multiple nodes write to the shared output directory. The
marker is written only after the run recorded an outcome (a pass or a
recorded failure); a job that dies first leaves no marker, so the cell is
rerun and resumes from its own result.json.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

# Elja asks for transfers to and from the NFS home to stay at or under
# 40000 Kbit/s; rsync --bwlimit takes KiB/s, so 5000 stays below it.
NFS_BWLIMIT_KIB = 5000


def job_resources() -> dict[str, str]:
    """Allocation of the whole Slurm job containing the controller step."""
    job = os.environ.get("SLURM_JOB_ID")
    if job is None or shutil.which("scontrol") is None:
        return {}
    done = subprocess.run(["scontrol", "show", "job", "-o", job],
                          capture_output=True, text=True, check=False)
    return dict(re.findall(r"\b(NumTasks|NumNodes|NodeList)=(\S+)", done.stdout))


def cell_environment(plan: dict) -> dict[str, str]:
    environment = os.environ.copy()
    # The scheduler's executor starts the rule in a one-task step of the job;
    # the campaign script checks its ranks against the job's allocation.
    resources = job_resources()
    if "NumTasks" in resources:
        environment["SLURM_NTASKS"] = resources["NumTasks"]
    if "NumNodes" in resources:
        environment["GPR_ALLOC_NODES"] = resources["NumNodes"]
        environment["SLURM_JOB_NUM_NODES"] = resources["NumNodes"]
        environment["SLURM_NNODES"] = resources["NumNodes"]
    if "NodeList" in resources:
        environment["SLURM_JOB_NODELIST"] = resources["NodeList"]
        environment["SLURM_NODELIST"] = resources["NodeList"]
    for name in ("SLURM_STEP_NUM_NODES", "SLURM_STEP_NODELIST"):
        environment.pop(name, None)
    for name in ("GPR_MPI_RANKS", "GPR_MPI_LAUNCHER", "GPR_GPU_PREFIX", "GPR_ENVIRONMENT_GPU_LIBRARY", "GPR_KERNEL_FLOAT_LIB", "GPR_TRAINING_PRODUCT_LIB",
                 "GPR_NATIVE_PROFILE", "GPR_TALP_LIBRARY", "GPR_NSYS_EXECUTABLE", "GPR_MPIP_LIBRARY", "MPIP", "GPR_PERF_EXECUTABLE"):
        environment.pop(name, None)
    environment.update(plan["environment"])
    environment["GPR_STAGE_TIMEOUT"] = str(plan["stage_timeout_s"])
    if plan["case_timeout_s"]:
        environment["GPR_CASE_TIMEOUT"] = str(plan["case_timeout_s"])
    else:
        environment.pop("GPR_CASE_TIMEOUT", None)
    return environment


def sync(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if shutil.which("rsync") is None:
        shutil.copytree(source, destination, dirs_exist_ok=True)
        return
    subprocess.run(
        ["rsync", "-a", f"--bwlimit={NFS_BWLIMIT_KIB}", f"{source}/", f"{destination}/"],
        check=True,
    )


def recorded_outcome(cell: Path) -> str | None:
    """The status a finished cell wrote, or None when it never finished."""
    try:
        record = json.loads((cell / "result.json").read_text())
    except (OSError, ValueError):
        return None
    return record.get("status") if record.get("status") == "finished" else None


def run_cell(plan: dict, label: str, scratch_root: Path | None) -> tuple[int, Path]:
    index = plan["cell_index"][label]
    environment = cell_environment(plan)
    output = Path(environment["GPR_CAMPAIGN_OUTPUT"])
    cell = output / plan["set"] / label
    script = Path(plan["workflow"]) / "scripts/native_campaign.sbatch"
    staging = None
    nodes = int(environment.get("SLURM_JOB_NUM_NODES", environment.get("SLURM_NNODES", "1")))
    # Every rank's output must be visible to the controller collecting it.
    # Node-local scratch provides that guarantee only within a single node.
    if nodes == 1 and scratch_root is not None and scratch_root.is_dir():
        user_root = scratch_root / os.environ.get("USER", "user")
        user_root.mkdir(parents=True, exist_ok=True)
        staging = Path(tempfile.mkdtemp(
            prefix=os.environ.get("SLURM_JOB_ID", "local") + "-", dir=user_root))
        # The experiment name is the output directory's name, so the staged
        # tree keeps it; the MLflow store stays shared with the other cells.
        local = staging / output.name
        (local / plan["set"]).mkdir(parents=True)
        if cell.is_dir():
            sync(cell, local / plan["set"] / label)
        (output / "mlruns").mkdir(exist_ok=True)
        (local / "mlruns").symlink_to(output / "mlruns")
        environment["GPR_CAMPAIGN_OUTPUT"] = str(local)
        cell_local = local / plan["set"] / label
    else:
        cell_local = cell
    def terminate(signum, frame):
        # subprocess.call reaps its child when interrupted. Slurm sends the
        # termination signal to the other processes in the job step as well.
        raise SystemExit(128 + signum)

    previous_terminate = signal.signal(signal.SIGTERM, terminate)
    if staging is not None:
        print(f"native cell {label}: staged output {cell_local}", flush=True)
    try:
        code = subprocess.call(["bash", str(script), str(index)], env=environment)
    finally:
        signal.signal(signal.SIGTERM, previous_terminate)
        if staging is not None:
            try:
                if cell_local.is_dir():
                    sync(cell_local, cell)
            except BaseException:
                print(f"native cell {label}: copy failed; output retained at {cell_local}",
                      file=sys.stderr, flush=True)
                raise
            else:
                shutil.rmtree(staging, ignore_errors=True)
    return code, cell


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--label", required=True)
    parser.add_argument("--marker", type=Path, required=True)
    parser.add_argument("--scratch-root", type=Path,
                        help="node-local scratch (Elja: /scratch/users); omitted runs in place")
    args = parser.parse_args()
    plan_bytes = args.plan.read_bytes()
    plan = json.loads(plan_bytes)
    if args.label not in plan["cell_index"]:
        parser.error(f"label {args.label} is not in {args.plan}")
    code, cell = run_cell(plan, args.label, args.scratch_root)
    outcome = recorded_outcome(cell)
    if outcome is None:
        print(f"cell {args.label} recorded no outcome (exit {code})", file=sys.stderr)
        return code or 1
    args.marker.parent.mkdir(parents=True, exist_ok=True)
    args.marker.write_text(json.dumps({
        "label": args.label,
        "exit": code,
        "slurm_job": os.environ.get("SLURM_JOB_ID"),
        "plan_sha256": hashlib.sha256(plan_bytes).hexdigest(),
        "finished_utc": datetime.now(timezone.utc).isoformat(),
    }, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
