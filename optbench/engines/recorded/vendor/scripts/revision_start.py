#!/usr/bin/env python3
"""Run one start of an OptBench band problem with a given gprn binary.

usage: revision_start.py --root OPTBENCH --problem ID --template ID --start NAME
           --binary GPRN --round-cap N --timeout S --revision SHA --out DIR

Runs inside the OptBench environment (uv run --directory OPTBENCH). The
endpoint files and the argument vector come from OptBench itself, exactly as a
campaign cell writes them for this start; only the outer-iteration cap is
replaced by --round-cap, so a start that does not converge ends early. Writes
DIR/command.json, DIR/search.log and DIR/result.json (start, converged, calls,
rounds, the hashes of the binary and its library). The exit status is zero
whenever a result was written; whether the start converged is in the result.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import time
from pathlib import Path

from revision_compare import shared_library


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def parse_log(text: str) -> dict:
    """Convergence, the oracle calls to convergence and the outer rounds."""
    def find(pattern):
        found = re.findall(pattern, text, re.MULTILINE)
        return found[-1] if found else None

    calls = find(r"^Oracle calls \(to convergence\): (\d+)")
    rounds = find(r"^Outer relaxation iterations: (\d+)")
    return {"converged": find(r"^Converged: (\w+)"),
            "calls": int(calls) if calls else None,
            "rounds": int(rounds) if rounds else None}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--problem", required=True)
    parser.add_argument("--template", required=True)
    parser.add_argument("--start", required=True)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--round-cap", type=int, required=True)
    parser.add_argument("--timeout", type=float, default=1800)
    parser.add_argument("--revision", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    from optbench.campaign import geometry_archive, load_template, resolve_problem
    from optbench.engines.common import band_settings
    from optbench.gpridge_band import command, run_search, write_inputs
    from optbench.pes import load_pairs

    root = args.root.resolve()
    problem = resolve_problem(root, args.problem)
    template = load_template(root, args.template)
    if template.get("problem") != problem["id"]:
        raise SystemExit("the template does not name this problem")
    settings = band_settings(problem)
    pairs = load_pairs(geometry_archive(root, problem), settings["geometry"], settings["pairs"])
    chosen = [pair for pair in pairs if pair.name == args.start]
    if len(chosen) != 1:
        raise SystemExit(f"problem {args.problem} has no start {args.start}; "
                         f"it has {', '.join(pair.name for pair in pairs)}")
    settings = {**settings, "cap": args.round_cap}
    options = template.get("gpridge", {})
    binary = args.binary.resolve(strict=True)
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    work = out / "work"
    if work.exists():
        # A rerun keeps the earlier attempt beside the new one.
        work.rename(out / f"work.stale.{int(time.time())}")
    write_inputs(work, chosen[0])
    argv = command(str(binary), work, settings, options)
    env = os.environ.copy()
    threads = str(options.get("threads", 1))
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        env[key] = threads
    library = shared_library(binary.parent)
    identity = {"binary_sha256": digest(binary),
                "library_sha256": digest(library) if library else None}
    (out / "command.json").write_text(json.dumps({
        "argv": argv, "revision": args.revision, **identity,
        "inputs": {name: digest(work / name) for name in
                   ("reactant.con", "product.con", "potential.toml", "environment-types.txt")},
        "environment": {key: env[key] for key in
                        ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
    }, indent=2) + "\n")
    # The template's own search limit holds; the caller may only shorten it.
    limit = min(float(options.get("timeout", args.timeout)), args.timeout)
    began = time.perf_counter()
    with (out / "search.log").open("w") as log:
        returncode = run_search(argv, work, env, log, limit)
    wall = time.perf_counter() - began
    parsed = parse_log((out / "search.log").read_text(errors="replace"))
    result = {"schema": "gpridge-repro.revision-start/v1", "revision": args.revision,
              "problem": args.problem, "template": args.template, "start": args.start,
              "round_cap": args.round_cap, "returncode": returncode,
              "wall_seconds": round(wall, 2), **parsed, **identity}
    (out / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))
    return 0


if __name__ == "__main__":
    sys.exit(main())
