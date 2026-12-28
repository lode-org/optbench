#!/usr/bin/env python3
"""Launch transferred molecular cells with the source campaign's frozen workflow."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("template", "repro", "source", "build", "prefix", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--job", type=int, required=True)
    parser.add_argument("--partition", required=True)
    parser.add_argument("--memory", help="destination scheduler memory allocation per case")
    args = parser.parse_args()
    transfer = json.loads((args.template / f"transfer-{args.job}.json").read_text())
    launch = json.loads((args.template / f"launch-{args.job}.json").read_text())
    labels = [row["label"] for row in transfer["transferred"]]
    if not labels:
        raise ValueError("transfer contains no cells")
    checks = ((args.build / "runtime.json", launch["runtime_sha256"]),
              (args.template / "campaign.json", launch["manifest_sha256"]),
              (args.repro / "umaRuns/params/birkholz_dimer.toml", launch["params_sha256"]))
    for path, expected in checks:
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"transferred input differs: {path}")
    for name, expected in launch["workflow_files_sha256"].items():
        if hashlib.sha256((args.template / "workflow" / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"transferred workflow differs: {name}")
    memory = args.memory or next(item.split("=", 1)[1] for item in launch["command"] if item.startswith("--mem="))
    command = [sys.executable, str(args.template / "workflow/scripts/launch_native_campaign.py"),
               "--manifest", str(args.template / "campaign.json"),
               "--repro", str(args.repro), "--source", str(args.source),
               "--build", str(args.build), "--prefix", str(args.prefix),
               "--output", str(args.output), "--partition", args.partition,
               "--set", launch["set"], "--max-running", str(len(labels)),
               "--memory", memory, "--cpu-slots-per-rank", str(launch["cpu_slots_per_rank"])]
    if launch["mpi_ranks"]:
        command += ["--mpi-ranks", str(launch["mpi_ranks"])]
    command += ["--labels", *labels]
    subprocess.run(command, check=True)
    (args.output / "source-transfer.json").write_text(json.dumps(transfer, indent=2) + "\n")

if __name__ == "__main__":
    main()
