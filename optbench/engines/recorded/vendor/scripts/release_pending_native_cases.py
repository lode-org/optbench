#!/usr/bin/env python3
"""Release pending campaign cells for execution on another host."""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, required=True)
    parser.add_argument("--job", type=int, required=True)
    parser.add_argument("--destination", required=True)
    args = parser.parse_args()
    launch = json.loads((args.campaign / f"launch-{args.job}.json").read_text())
    manifest = json.loads((args.campaign / "campaign.json").read_text())
    listing = subprocess.check_output(
        ["squeue", "-h", "-r", "-j", str(args.job), "-t", "PENDING",
         "-o", "%i|%T"], text=True)
    requested = []
    for line in listing.splitlines():
        job, state = line.split("|")
        prefix, index = job.split("_")
        if int(prefix) != args.job or state != "PENDING":
            raise RuntimeError(f"unexpected queue row: {line}")
        spec = manifest["cells"][int(index)]
        if spec["label"] not in launch["labels"]:
            raise RuntimeError(f"cell is absent from campaign: {index}")
        requested.append((job, int(index), spec["label"]))
    record = {"source_job": args.job, "destination": args.destination,
              "source_revision": launch["source_revision"],
              "runtime_sha256": launch["runtime_sha256"],
              "manifest_sha256": launch["manifest_sha256"],
              "requested": requested, "transferred": [],
              "recorded_utc": datetime.now(timezone.utc).isoformat()}
    path = args.campaign / f"transfer-{args.job}.json"
    if path.exists():
        record = json.loads(path.read_text())
        if record["destination"] != args.destination:
            raise ValueError("transfer destination differs")
        requested = record["requested"]
    path.write_text(json.dumps(record, indent=2) + "\n")
    for job, index, label in requested:
        if any(row["job"] == job for row in record["transferred"]):
            continue
        queue = subprocess.run(["squeue", "-h", "-j", job, "-o", "%T"], capture_output=True, text=True)
        if queue.returncode and "Invalid job id" not in queue.stderr:
            raise RuntimeError(queue.stderr)
        state = queue.stdout.strip()
        if state == "PENDING":
            subprocess.run(["scancel", "--state=PENDING", job], check=True)
            queue = subprocess.run(["squeue", "-h", "-j", job, "-o", "%T"], capture_output=True, text=True)
            if queue.returncode and "Invalid job id" not in queue.stderr:
                raise RuntimeError(queue.stderr)
            state = queue.stdout.strip()
        spec = manifest["cells"][index]
        cell = args.campaign / spec["set"] / label
        if not state and not cell.exists():
            record["transferred"].append({"job": job, "index": index, "label": label,
                                          "verification": "absent from queue and no case output"})
        elif state not in ("RUNNING", "COMPLETING", ""):
            raise RuntimeError(f"unconfirmed task state for {job}: {state}")
        path.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record))

if __name__ == "__main__":
    main()
