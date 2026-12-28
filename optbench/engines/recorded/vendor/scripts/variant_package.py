#!/usr/bin/env python3
"""Package a variant build as a runtime, then verify it; write the record.

usage: variant_package.py --build BUILD.json --repro DIR --prefix DIR --software DIR
           --config VARIANT.yaml --out PACKAGE.json

The runtime directory is <software>/runtime-<sha9>-<name>; an existing one is
reused only when its complete archive and build inputs match. A different
build gets a suffix derived from its input hashes. scripts/package_native_runtime.py
writes the directory, runtime.json and the archive; this wrapper then runs
the same verification the board launcher runs (files against runtime.json,
archive hash and members, and the variant's required and forbidden driver
flags) and records its result.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from runtime_cli import CliError, verify_runtime  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--repro", type=Path, required=True)
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--software", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    build = json.loads(args.build.read_text())
    variant = yaml.safe_load(args.config.read_text())["variant"]
    destination = args.software / f"runtime-{build['revision'][:9]}-{build['name']}"
    if destination.exists() or destination.with_name(destination.name + ".tar.gz").exists():
        if not (destination / "runtime.json").is_file() or not destination.with_name(destination.name + ".tar.gz").is_file():
            print(f"variant_package: {destination} already exists but is incomplete", file=sys.stderr)
            return 1
    flags = variant.get("package", {}) or {}
    include_gpu = flags.get("include_gpu_transports", False)
    if not isinstance(include_gpu, bool):
        raise ValueError("package.include_gpu_transports must be true or false")
    transport_arguments = " --include-gpu-transports" if include_gpu else ""
    worktree = Path(build["worktree"])
    saddle = Path(build.get("saddle_library") or worktree / "subprojects/rgsaddle-headers/target/release/librgsaddle.so")
    env = dict(os.environ, GPR_ENV_PREFIX=str(args.prefix), GPR_REPRO_ROOT=str(args.repro))
    command = (f"set -euo pipefail; source {args.repro}/scripts/native_environment.sh; "
               f"python {args.repro}/scripts/package_native_runtime.py --build {build['build_dir']} "
               f"--saddle-library {saddle} --destination {destination} --source-revision {build['revision']} --reuse{transport_arguments}")
    done = subprocess.run(["bash", "-c", command], env=env, text=True, capture_output=True)
    if done.returncode != 0:
        sys.stderr.write(done.stdout + done.stderr)
        return done.returncode
    packaged = json.loads(done.stdout.strip().splitlines()[-1])
    destination = Path(packaged["runtime"])
    try:
        check = verify_runtime(destination, args.prefix, packaged["archive_sha256"],
                               flags.get("require_flags"), flags.get("forbid_flags"))
    except CliError as error:
        print(f"variant_package: {error}", file=sys.stderr)
        return 1
    record = {"name": build["name"], "revision": build["revision"], "tree": build["tree"],
              "runtime": str(destination), "archive": packaged["archive"],
              "archive_sha256": packaged["archive_sha256"], "files": packaged["files"],
              "runtime_check": check, "build_record": str(args.build),
              "source_wraps": build.get("wraps", []),
              "meson_fallbacks": build.get("meson_fallbacks", []),
              "saddle_build": build.get("saddle_build")}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record))
    return 0


if __name__ == "__main__":
    sys.exit(main())
