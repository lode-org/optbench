#!/usr/bin/env python3
"""Rebuild a pinned UMA oracle for its deployment device and retain provenance.

The package is traced on the device named by --device (cpu by default): an
AOTI package compiles for one device, so the GPU boards run packages minted
on the GPU partition with --device cuda.
"""
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
import zipfile


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--exporter", type=Path, required=True)
    parser.add_argument("--label", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--device", default="cpu", choices=("cpu", "cuda"),
                        help="device the package is traced for (default cpu)")
    args = parser.parse_args()
    case = next(row for row in json.loads(args.manifest.read_text())["cells"]
                if row["label"] == args.label)
    if Path(args.label).name != args.label:
        raise ValueError("label must be a file name")
    original = args.data / case["model"]
    if sha(original) != case["sha256"]:
        raise ValueError("original oracle differs from its frozen manifest")
    geometry = args.data / case["reference"]
    args.output.mkdir(parents=True, exist_ok=False)
    package = args.output / (args.label + ".pt2")
    env = dict(os.environ)
    temporary = args.output / "build"
    temporary.mkdir()
    env["TMPDIR"] = str(temporary)
    env["TORCHINDUCTOR_CACHE_DIR"] = str(temporary / "inductor")
    command = [sys.executable, str(args.exporter), "--model", "uma-s-1p1",
               "--device", args.device, "--atoms", str(geometry),
               "--charge", str(case["charge"]), "--spin", str(case["spin"]),
               "--label", args.label, "--task", case["task"],
               "--molecular-box", str(case["box"]), "--out", str(package)]
    record = {"command": command, "device": args.device, "host": platform.node(),
              "cpu": subprocess.check_output(["lscpu", "-J"], text=True),
              "affinity": sorted(os.sched_getaffinity(0)),
              "manifest_sha256": sha(args.manifest),
              "original_oracle": str(original), "original_sha256": sha(original),
              "geometry_sha256": sha(geometry), "exporter_sha256": sha(args.exporter),
              "execstack_helper_sha256": sha(args.exporter.with_name("aoti_execstack.py")),
              "toolchain": {key: env.get(key) for key in ("CC", "CXX", "LD_LIBRARY_PATH")},
              "packages": {name: importlib.metadata.version(name)
                           for name in ("torch", "fairchem-core", "e3nn", "numpy", "ase", "vesin")}}
    (args.output / "provenance.json").write_text(json.dumps(record, indent=2) + "\n")
    start = time.monotonic()
    with (args.output / "export.log").open("w") as log:
        result = subprocess.run(command, env=env, stdout=log, stderr=subprocess.STDOUT)
    record["exit_code"] = result.returncode
    record["wall_s"] = time.monotonic() - start
    if result.returncode == 0:
        record["package_sha256"] = sha(package)
        with zipfile.ZipFile(package) as archive:
            record["metadata"] = {name: json.loads(archive.read(name))
                                  for name in archive.namelist()
                                  if name.endswith("_metadata.json")}
    (args.output / "result.json").write_text(json.dumps(record, indent=2) + "\n")
    return result.returncode


if __name__ == "__main__":
    raise SystemExit(main())
