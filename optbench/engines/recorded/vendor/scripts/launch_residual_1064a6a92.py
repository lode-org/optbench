#!/usr/bin/env python3
"""Replace recorded GP campaigns with the verified residual-selection runtime."""

import argparse
import getpass
import json
import os
from pathlib import Path
import socket
import subprocess
import sys

REVISION = "1064a6a924e4e589c4cd1e3f0581b2938f0bc278"
TERRA_BAKER = {"01_hcn", "02_hcch", "03_h2co", "04_ch3o", "05_cyclopropyl",
               "10_tetrazine", "11_trans_butadiene", "19_hnccs", "24_h2cnh", "25_hcnh2"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host", choices=("terra", "elja"), required=True)
    parser.add_argument("--replace-obsolete", action="store_true", required=True)
    parser.add_argument("--baker-only", action="store_true")
    args = parser.parse_args()
    terra = args.host == "terra"
    root = Path(__file__).resolve().parents[1]
    expected_user = "rgoswami" if terra else "rog32"
    if getpass.getuser() != expected_user or not root.is_dir():
        raise RuntimeError("host placement does not match the selected deployment")
    if terra and socket.gethostname().split(".")[0] != "rgam5terra":
        raise RuntimeError("Terra hostname does not match")
    source = root / "software/native-1064a6a92"
    installed = json.loads((source / "installation.json").read_text())
    if installed["source_revision"] != REVISION:
        raise RuntimeError("installed runtime does not match the verified source")
    env = os.environ.copy()
    if terra:
        env["SLURM_CONF"] = "/etc/slurm-llnl/slurm.conf"
    old = ["12132"] if terra else ["1812727", "1812750", "1812860", "1812899"]
    queue = subprocess.check_output(
        ["squeue", "-h", "-r", "-u", expected_user, "-o", "%i|%j|%T"],
        env=env, text=True)
    rows = [line.split("|") for line in queue.splitlines()]
    selected = [row for row in rows if row[0].split("_")[0] in old]
    if any(row[1] != "gpr-native44" for row in selected):
        raise RuntimeError("recorded job root includes a different workload")
    record = root / "results/campaign-replacement-1064a6a92" / f"{args.host}.json"
    record.parent.mkdir(parents=True, exist_ok=True)
    payload = {"host": socket.gethostname(), "user": expected_user,
               "replacement_revision": REVISION, "jobs": selected,
               "reason": "The selected pair residual is discarded after a force contradiction; the replacement retains it and uses element pair scales.",
               "artifacts": "Original campaign directories are retained.",
               "cancelled": False}
    if record.exists():
        payload = json.loads(record.read_text())
        if payload["replacement_revision"] != REVISION or not payload["cancelled"]:
            raise RuntimeError("campaign replacement record is incomplete")
    else:
        record.write_text(json.dumps(payload, indent=2) + "\n")
    targets = sorted({row[0].split("_")[0] for row in selected})
    if targets:
        subprocess.run(["scancel", "--user", expected_user, *targets], env=env, check=True)
    payload["cancelled"] = True
    record.write_text(json.dumps(payload, indent=2) + "\n")
    prefix = root.parent / "gpr_optim/.pixi/envs/scalapack"
    for dataset in (("baker",) if terra or args.baker_only else ("birkholz", "baker")):
        name = "baker" if dataset == "baker" else "element"
        manifest = root / f"umaRuns/config/native_{name}_residual_1064a6a92.json"
        config = json.loads(manifest.read_text())
        labels = [cell["label"] for cell in config["cells"] if cell["set"] == dataset]
        if dataset == "baker":
            if not TERRA_BAKER <= set(labels):
                raise RuntimeError("Baker placement includes unknown cases")
            labels = [label for label in labels if (label in TERRA_BAKER) == terra]
        else:
            labels = [label for label in labels if label not in {"12_h2co", "14_hydro"}]
        output = root / f"results/{args.host}-{name}-residual-1064a6a92-{dataset}"
        command = [str(prefix / "bin/python"), str(root / "scripts/launch_native_campaign.py"),
                   "--repro", str(root), "--manifest", str(manifest),
                   "--source", str(source), "--build", str(source / "build-native"),
                   "--prefix", str(prefix), "--output", str(output),
                   "--partition", "cpu" if terra else "any_cpu", "--set", dataset,
                   "--max-running", str(3 if terra else (18 if dataset == "birkholz" else 12)),
                   "--memory", "6G" if terra else "12G",
                   "--cpu-slots-per-rank", "4", "--mpi-ranks", "1", "--labels", *labels]
        subprocess.run(command, env=env, check=True)


if __name__ == "__main__":
    main()
