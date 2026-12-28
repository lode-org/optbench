#!/usr/bin/env python3
"""Trace a recorded native GPU command while preserving its search artifacts."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--argv", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--debugger", required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    command = json.loads(args.argv.read_text())
    start = next(i for i, value in enumerate(command) if Path(value).name in ("gprn", "gprd"))
    command = command[start:]
    original = args.argv.parent.parent
    command = [value.replace(str(original), str(args.output)) for value in command]
    (args.output / "band").mkdir()
    (args.output / "saddle").mkdir()
    program = Path(command[0])
    (args.output / "inputs.json").write_text(json.dumps({
        "original_argv": str(args.argv), "command": command,
        "program_sha256": hashlib.file_digest(program.open("rb"), "sha256").hexdigest(),
        "job_id": os.environ.get("SLURM_JOB_ID")}, indent=2) + "\n")
    commands = args.output / "commands.gdb"
    commands.write_text("""set pagination off
set confirm off
set print frame-arguments none
run
thread apply all bt 24
info registers
info sharedlibrary
x/12i $pc-16
""")
    os.environ["DEBUGINFOD_URLS"] = ""
    with (args.output / "debugger.log").open("w") as log:
        result = subprocess.run([args.debugger, "-nx", "-nh", "--batch", "-x", str(commands),
                                 "--args", *command], cwd=args.output / "band",
                                stdout=log, stderr=subprocess.STDOUT, timeout=180)
    (args.output / "exit-status").write_text(str(result.returncode) + "\n")
    print(json.dumps({"output": str(args.output), "debugger_returncode": result.returncode}))


if __name__ == "__main__":
    main()
