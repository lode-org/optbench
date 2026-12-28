#!/usr/bin/env python3
"""Run bounded floating-point checks and retain host and input provenance."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import socket
import subprocess
import sys
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expected-host", required=True)
    parser.add_argument("--source-revision", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("checks", type=Path, nargs="+")
    args = parser.parse_args()
    if socket.gethostname() != args.expected_host:
        raise RuntimeError("numeric checks require the named host")
    args.output.mkdir(parents=True, exist_ok=False)
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    os.nice(10)
    resource.setrlimit(resource.RLIMIT_AS, (512 * 1024**2, 512 * 1024**2))
    records = []
    status = 0
    for check in args.checks:
        started = time.monotonic()
        result = subprocess.run([sys.executable, str(check)], capture_output=True,
                                text=True, timeout=120, check=False)
        paths = (check, check.with_suffix(".sollya"))
        record = {
            "check": check.name,
            "inputs_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                              for p in paths},
            "returncode": result.returncode,
            "wall_seconds": time.monotonic() - started,
            "stdout": result.stdout, "stderr": result.stderr,
        }
        records.append(record)
        status = status or result.returncode
        (args.output / (check.stem + ".json")).write_text(
            json.dumps(record, indent=2) + "\n")
    report = {
        "host": socket.gethostname(), "platform": platform.platform(),
        "source_revision": args.source_revision,
        "runner_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "cpu_affinity": sorted(os.sched_getaffinity(0)),
        "address_space_limit_bytes": 512 * 1024**2,
        "oracle_calls": 0, "returncode": status, "checks": records,
    }
    (args.output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return status


if __name__ == "__main__":
    sys.exit(main())
