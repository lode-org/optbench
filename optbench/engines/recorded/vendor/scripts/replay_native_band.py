#!/usr/bin/env python3
"""Replay a recorded band with retained GP history and a stated outer-step limit."""

import argparse
import json
import os
from pathlib import Path
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--runtime", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--outer-iterations", type=int, required=True)
    parser.add_argument("--timeout", type=float, default=120.0)
    args = parser.parse_args()
    if not 0.0 < args.timeout < float("inf"):
        parser.error("timeout must be finite and positive")
    if args.outer_iterations < 1:
        parser.error("outer iterations must be positive")
    repro = Path(__file__).resolve().parents[1]
    os.environ["GPR_SOURCE_ROOT"] = str(args.source)
    os.environ["GPR_REPRO_ROOT"] = str(repro)
    sys.path.insert(0, str(repro / "umaRuns/workflow/scripts"))
    from run_native_case import execute, oracle_calls, digest, dump_json
    original = args.case / "band/gprn.argv.json"
    command = json.loads(original.read_text())
    start = next(i for i, value in enumerate(command) if Path(value).name == "gprn")
    command = command[start:]
    command[0] = str(args.runtime / "gprn")
    args.output.mkdir(parents=True, exist_ok=False)
    def option(name, value):
        if name in command:
            command[command.index(name)+1] = str(value)
        else:
            command.extend([name, str(value)])
    for name, value in [("--max-iterations", args.outer_iterations), ("--gp-report-level", 1),
                        ("--band-refinements", 0),
                        ("--trace-band-history", "true"), ("--trace-con", args.output / "history.con"),
                        ("--output", args.output / "band.h5"), ("--write-con", args.output / "band.con"),
                        ("--gp-observation-archive", args.output / "obs-archive"),
                        ("--mlflow-store", args.output / "mlruns")]:
        option(name, value)
    if "--oracle-stencil" in command:
        option("--oracle-stencil", args.output / "oracle-stencil.json")
    os.environ["GPR_TRAINING_AUDIT"] = str(args.output / "training-audit.txt")
    inputs = [original, args.runtime / "runtime.json", Path(__file__)]
    inputs += [Path(command[command.index(flag)+1]) for flag in ("--reactant", "--product", "--model")]
    hashes = {str(p): digest(p) for p in inputs}
    dump_json(args.output / "inputs.json", {"scope": "diagnostic band replay, not a convergence benchmark",
              "outer_iteration_limit": args.outer_iterations, "input_sha256": hashes})
    result = execute(command, args.output, "gprn", args.timeout)
    result["oracle_calls"] = oracle_calls((args.output / "gprn.log").read_text())
    result["history_written"] = (args.output / "history.con").is_file() and (args.output / "band.h5").is_file()
    result["source_unchanged"] = all(digest(path) == value for path, value in hashes.items())
    dump_json(args.output / "result.json", result)
    print(json.dumps(result), flush=True)
    if result["returncode"] not in (0, 2) or not result["history_written"] or not result["source_unchanged"]:
        raise RuntimeError("band replay did not retain a complete diagnostic result")


if __name__ == "__main__":
    main()
