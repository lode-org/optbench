#!/usr/bin/env python3
"""Run one recorded gprn or gprd command, keep its log and state its count."""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import time
from pathlib import Path

# The driver prints its total only when the search has closed its count.
TOTAL = {
    "gprn": r"Oracle calls \(to convergence\):\s*(\d+)",
    "gprd": r"Oracle calls \(dimer total\):\s*(\d+)",
}


def stated(text: str, program: str) -> dict:
    """The verdict and the count at the end of a log. A missing value is None."""
    converged = re.findall(r"^Converged:\s*(yes|no)", text, re.MULTILINE)
    total = re.findall(TOTAL[program], text)
    return {
        "converged": converged[-1] == "yes" if converged else None,
        "oracle_calls": int(total[-1]) if total else None,
    }


def source_revision(command: list[str], program: str) -> str | None:
    """The revision that the runtime of this program states."""
    for word in command:
        manifest = Path(word).parent / "runtime.json"
        if Path(word).name == program and manifest.is_file():
            return json.loads(manifest.read_text(encoding="utf-8")).get("source_revision")
    return None


def execute(command: list[str], log: Path, events: Path | None) -> int:
    """Run the command in this directory. OptBench holds the limit."""
    began = time.monotonic()
    with log.open("w", encoding="utf-8") as stream:
        child = subprocess.Popen(
            command,
            stdout=stream if events is None else subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            errors="replace",
            bufsize=1,
        )
        if events is not None:
            with events.open("w", encoding="utf-8") as clock:
                for line in child.stdout:
                    stream.write(line)
                    event = {"seconds": time.monotonic() - began, "line": line.rstrip()}
                    clock.write(json.dumps(event) + chr(10))
                    clock.flush()
        return child.wait()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Recorded native command.")
    parser.add_argument("--program", choices=sorted(TOTAL), required=True)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--record", type=Path, required=True)
    parser.add_argument("--events", type=Path, help="also keep the time of every output line")
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command:
        parser.error("the native command is missing")
    began = time.monotonic()
    code = execute(command, args.log, args.events)
    record = {
        "program": args.program,
        "source_revision": source_revision(command, args.program),
        "returncode": code,
        "wall_s": time.monotonic() - began,
        **stated(args.log.read_text(encoding="utf-8", errors="replace"), args.program),
        "log": str(args.log),
    }
    args.record.write_text(json.dumps(record, indent=2) + chr(10), encoding="utf-8")
    return code


if __name__ == "__main__":
    sys.exit(main())
