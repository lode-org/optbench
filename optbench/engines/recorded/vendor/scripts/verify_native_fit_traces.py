#!/usr/bin/env python3
"""Compare complete retained-fit traces across CPU and rank/thread runs.

Each input is a fit-replay directory or its tar archive. Both a single
retained fit and a completed scaling plan use the existing replay records.
Only the candidate runtime is compared; a paired baseline can be a different
binary. Timing and memory measurements are excluded from numerical identity.
The default requires component fingerprints, which native single-rank fits
record. --optimizer-only compares the optimizer records available at every
layout; it does not claim to compare unrecorded covariance or factor entries.
"""

import argparse
import collections
import hashlib
import json
from pathlib import Path
import tarfile

from replay_native_fit import fit_identity


def retained_records(source):
    suffixes = ("/comparison/scaling.json", "/inputs.json",
                "/corrected/result.json", "/corrected/runtime.json",
                "/corrected/fit.log")
    records = {}
    if source.is_dir():
        for path in source.rglob("*"):
            if path.is_file() and ("/" + str(path.relative_to(source))).endswith(suffixes):
                records["/" + str(path.relative_to(source))] = path.read_text()
    else:
        with tarfile.open(source, mode="r|*") as archive:
            for member in archive:
                if member.isfile() and ("/" + member.name).endswith(suffixes):
                    records["/" + member.name] = archive.extractfile(member).read().decode()
    return records


def checked_runs(source, optimizer_only=False):
    records = retained_records(source)
    results = sorted(name for name in records if name.endswith("/corrected/result.json"))
    plans = [name for name in records if name.endswith("/comparison/scaling.json")]
    if plans:
        if len(plans) != 1:
            raise ValueError(f"{source}: expected one scaling plan")
        index = json.loads(records[plans[0]])
        plan = index["plan"]
        expected = len(plan["layouts"]) * plan["repetitions"] + 2 * len(plan.get("profiles", []))
        if len(index["runs"]) != expected or len(results) != expected:
            raise ValueError(f"{source}: incomplete scaling plan")
        root = plans[0].removesuffix("/scaling.json")
        expected_results = set()
        for run in index["runs"]:
            if run.get("exit_code") != 0 or run.get("numerics_validated") is not True:
                raise ValueError(f"{source}: unfinished or unvalidated run {run['name']}")
            expected_results.add(root + "/" + run["name"] + "/corrected/result.json")
        if set(results) != expected_results:
            raise ValueError(f"{source}: recorded runs differ from the scaling plan")
    elif len(results) != 1:
        raise ValueError(f"{source}: expected one complete fit or a scaling plan")

    for name in results:
        folder = name.removesuffix("/corrected/result.json")
        result = json.loads(records[name])
        fit = fit_identity(result)
        log = records[folder + "/corrected/fit.log"]
        trace = [line for line in log.splitlines() if line.startswith("[map-")]
        required = {"[map-kernel-input]", "[map-kernel]", "[map-objective]",
                    "[map-gradient]", "[map-evaluation]", "[map-rgmin]"}
        if optimizer_only:
            required = {"[map-evaluation]", "[map-rgmin]"}
            trace = [line for line in trace if line.split("]")[0] + "]" in required]
        counts = dict(collections.Counter(line.split("]")[0] + "]" for line in trace))
        if not required.issubset(counts):
            raise ValueError(f"{source}:{folder}: missing required numerical trace")
        if not optimizer_only:
            if counts["[map-objective]"] != fit["objective_count"]:
                raise ValueError(f"{source}:{folder}: objective trace is incomplete")
            # gradient_count counts covariance components. The split profiler
            # counts complete likelihood gradients, as does this trace.
            gradients = {row["gradient_split_calls"]
                         for row in result["fit_phase_metrics_by_rank"]}
            if gradients != {counts["[map-gradient]"]}:
                raise ValueError(f"{source}:{folder}: gradient trace is incomplete")
        inputs = json.loads(records[folder + "/inputs.json"])
        identity = {key: inputs[key] for key in (
            "input_sha256", "merged_data_sha256", "seed_kernel_sha256",
            "environment_types_sha256")}
        identity["native_input_files"] = {
            key: item["sha256"] for key, item in inputs["native_input_files"].items()}
        runtime = json.loads(records[folder + "/corrected/runtime.json"])
        values = dict(inputs=identity, fit=fit, trace=trace,
                      library=runtime["gp_library_sha256"],
                      executable=runtime["source_program_sha256"])
        summary = dict(source=str(source), run=folder, fit_seconds=result["fit_seconds"],
                       observations=result["observations"], trace_counts=counts,
                       trace_sha256=hashlib.sha256(
                           ("\n".join(trace) + "\n").encode()).hexdigest())
        yield values, summary


def verify(sources, optimizer_only=False):
    reference = None
    count = 0
    for source in sources:
        for values, summary in checked_runs(source, optimizer_only):
            print(json.dumps(summary, sort_keys=True))
            if reference is None:
                reference = values
            elif values != reference:
                differing = [key for key in reference if values[key] != reference[key]]
                raise ValueError(
                    f"{source}:{summary['run']}: mismatch in {', '.join(differing)}")
            count += 1
    if count < 2:
        raise ValueError("at least two completed fits are required")
    scope = "optimizer traces" if optimizer_only else "component and optimizer traces"
    print(f"{count} fits match in inputs, binaries, {scope}, parameters and prediction errors.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources", type=Path, nargs="+")
    parser.add_argument("--optimizer-only", action="store_true",
                        help="compare optimizer records; component fingerprints are not required")
    args = parser.parse_args()
    verify(args.sources, args.optimizer_only)


if __name__ == "__main__":
    main()
