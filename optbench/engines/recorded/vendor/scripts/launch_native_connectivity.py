#!/usr/bin/env python3
"""Launch reproducible IRC connectivity checks for a retained native campaign."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

FILES = (
    "analysis/validate_native_connectivity.py",
    "scripts/validate_connectivity.sbatch", "scripts/native_environment.sh",
    "umaRuns/workflow/scripts/run_native_case.py",
    "umaRuns/workflow/scripts/native_acceptance.py",
    "umaRuns/workflow/scripts/con_positions.py",
)
REPRO = Path(__file__).resolve().parents[1]


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, required=True)
    parser.add_argument("--set", choices=("baker", "birkholz"), required=True)
    parser.add_argument("--labels", nargs="+", required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--partition", required=True)
    parser.add_argument("--max-running", type=int, default=4)
    parser.add_argument("--dx", type=float, default=0.1)
    parser.add_argument("--max-steps", type=int, default=500)
    args = parser.parse_args()
    for name in ("campaign", "source", "build", "prefix", "output"):
        setattr(args, name, getattr(args, name).resolve())
    if args.max_running < 1:
        parser.error("--max-running must be positive")
    selection = []
    for label in args.labels:
        cell = args.campaign / args.set / label
        path = cell / "result.json"
        saved = json.loads(path.read_text())
        if saved["case"]["label"] != label or saved["case"]["set"] != args.set:
            raise ValueError("campaign cell identity mismatch")
        selection.append({"cell": str(cell), "set": args.set, "label": label,
                          "source_result_sha256": digest(path)})
    args.output.mkdir(parents=True, exist_ok=False)
    workflow = args.output / "workflow"
    hashes = {}
    for name in FILES:
        target = workflow / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes((REPRO / name).read_bytes())
        hashes[name] = digest(target)
    manifest = args.output / "selection.json"
    manifest.write_text(json.dumps(selection, indent=2) + "\n")
    logs = args.output / "logs"
    logs.mkdir()
    environment = os.environ.copy()
    environment.update(GPR_REPRO_ROOT=str(REPRO), GPR_WORKFLOW_ROOT=str(workflow),
                       GPR_SOURCE_ROOT=str(args.source), GPR_BUILD_DIR=str(args.build),
                       GPR_ENV_PREFIX=str(args.prefix))
    command = ["sbatch", "--parsable", f"--partition={args.partition}",
               f"--array=0-{len(selection)-1}%{args.max_running}",
               "-o", str(logs / "%A_%a.log"),
               str(workflow / "scripts/validate_connectivity.sbatch"),
               "--selection", str(manifest), "--output", str(args.output),
               "--dx", str(args.dx), "--max-steps", str(args.max_steps)]
    completed = subprocess.run(command, env=environment, capture_output=True, text=True, check=True)
    job = completed.stdout.strip()
    record = {"job": job, "command": command, "selection_sha256": digest(manifest),
              "workflow_files_sha256": hashes,
              "source": str(args.source), "build": str(args.build),
              "runtime_manifest_sha256": digest(args.build / "runtime.json"),
              "requested_cases": selection}
    (args.output / "launch.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record))


if __name__ == "__main__":
    main()
