#!/usr/bin/env python3
"""Deploy the fitted mean runtime with explicit element-pair labels."""

import argparse
import getpass
import json
import os
from pathlib import Path
import socket
import subprocess
import time

REVISION = "22a2b77672f62740aaf584019dd9a8a9b5a063eb"
SHORT = REVISION[:9]
REASON = (
    "Replace reactive-subtype fits with explicit element-pair scales and the "
    "verified fitted mean representation. Original geometries and logs are retained."
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host", choices=("terra", "elja"), required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    terra = args.host == "terra"
    user = "rgoswami" if terra else "rog32"
    if getpass.getuser() != user:
        raise RuntimeError("deployment user differs from host selection")
    if terra and socket.gethostname().split(".")[0] != "rgam5terra":
        raise RuntimeError("Terra hostname differs from deployment selection")
    source = root / f"software/native-{SHORT}"
    installation = json.loads((source / "installation.json").read_text())
    if installation["source_revision"] != REVISION:
        raise RuntimeError("installed source differs from verified revision")
    prefix = root.parent / "gpr_optim/.pixi/envs/scalapack"
    manifest = root / f"umaRuns/config/native_element_fitted_{SHORT}.json"
    config = json.loads(manifest.read_text())
    if len(config["cells"]) != 20 or not config["pair_environment_types"]:
        raise RuntimeError("expected 20 explicitly typed Birkholz cases")
    for cell in config["cells"]:
        rows = (root / "data" / cell["environment_types"]).read_text().splitlines()
        labels = [list(map(int, row.split())) for row in rows
                  if row.strip() and not row.lstrip().startswith("#")]
        if not labels or any(len(row) != 3 or row[0] != index or row[1] != row[2]
                             for index, row in enumerate(labels)):
            raise RuntimeError(f"element map differs from atomic numbers: {cell['label']}")
    env = os.environ.copy()
    if terra:
        env["SLURM_CONF"] = "/etc/slurm-llnl/slurm.conf"
    old = {"12150"} if terra else {"1812980", "1813014"}
    record = root / f"results/campaign-replacement-{SHORT}/{args.host}.json"
    record.parent.mkdir(parents=True, exist_ok=True)
    queue = subprocess.check_output(
        ["squeue", "-h", "-r", "-u", user, "-o", "%i|%j|%T"], env=env, text=True)
    jobs = [row.split("|") for row in queue.splitlines()
            if row.split("|", 1)[0].split("_")[0] in old]
    if any(row[1] != "gpr-native44" for row in jobs):
        raise RuntimeError("replacement roots include a different workload")
    if record.exists():
        payload = json.loads(record.read_text())
        if payload["replacement_revision"] != REVISION:
            raise RuntimeError("replacement record identifies a different runtime")
    else:
        payload = {"host": socket.gethostname(), "replacement_revision": REVISION,
                   "jobs": jobs, "reason": REASON, "launched": []}
        record.write_text(json.dumps(payload, indent=2) + "\n")
    targets = sorted({row[0].split("_")[0] for row in jobs})
    if targets:
        subprocess.run(["scancel", "--user", user, *targets], env=env, check=True)
        for _ in range(30):
            live = subprocess.check_output(
                ["squeue", "-h", "-r", "-u", user, "-o", "%i"], env=env, text=True)
            if not any(row.split("_")[0] in old for row in live.splitlines()):
                break
            time.sleep(1)
        else:
            raise RuntimeError("replaced jobs are still terminating")
    payload["cancelled"] = True
    record.write_text(json.dumps(payload, indent=2) + "\n")
    modes = ("cpu",) if terra else ("cpu", "gpu")
    for mode in modes:
        if mode in payload["launched"]:
            continue
        gpu = mode == "gpu"
        labels = [cell["label"] for cell in config["cells"]
                  if (cell["label"] in {"12_h2co", "14_hydro"}) == terra]
        if gpu:
            labels = ["14_hydro"]
        selected_manifest = root / (
            f"umaRuns/config/native_{'gpu_' if gpu else ''}element_fitted_{SHORT}.json")
        output = root / f"results/{args.host}-{'gpu-' if gpu else ''}element-fitted-{SHORT}-birkholz"
        if not list(output.glob("launch-*.json")):
            command = [str(prefix / "bin/python"), str(root / "scripts/launch_native_campaign.py"),
                       "--repro", str(root), "--manifest", str(selected_manifest),
                       "--source", str(source), "--build", str(source / "build-native"),
                       "--prefix", str(prefix), "--output", str(output),
                       "--partition", "gpu-8xA100" if gpu else ("cpu" if terra else "any_cpu"),
                       "--set", "birkholz", "--max-running", str(1 if gpu else (2 if terra else 18)),
                       "--memory", "24G" if gpu else "12G", "--cpu-slots-per-rank", "4",
                       "--mpi-ranks", "1", "--labels", *labels]
            subprocess.run(command, env=env, check=True)
        payload["launched"].append(mode)
        record.write_text(json.dumps(payload, indent=2) + "\n")
    roots = (["terra-element-residual-1064a6a92-birkholz"] if terra else
             ["elja-element-residual-1064a6a92-birkholz", "elja-gpu-element-1064a6a92-birkholz"])
    for name in roots:
        subprocess.run([str(prefix / "bin/python"), str(root / "scripts/interrupt_native_campaign.py"),
                        "--root", str(root / "results" / name), "--reason", REASON],
                       env=env, check=True)


if __name__ == "__main__":
    main()
