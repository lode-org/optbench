#!/usr/bin/env python3
"""Measure repeated fresh native searches with frozen runtimes and one protocol."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import sysconfig
import time

from launch_native_campaign import freeze_campaign_workflow


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-result", type=Path, required=True)
    parser.add_argument("--runtime", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--baseline-runtime", type=Path)
    parser.add_argument("--baseline-source", type=Path)
    parser.add_argument("--keep-thread-settings", action="store_true",
                        help="retain the reference kernel and linear-algebra thread counts")
    parser.add_argument("--params", type=Path, required=True)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--ranks", type=int, nargs="+", default=[1, 2, 4, 8])
    parser.add_argument("--trials", type=int, default=3)
    parser.add_argument("--timeout", type=int, default=120, help="maximum seconds per search or validation stage")
    parser.add_argument("--cpu-list", help="comma-separated logical core IDs for Open MPI 5")
    args = parser.parse_args()
    paired = args.baseline_runtime is not None
    if paired != (args.baseline_source is not None):
        parser.error("baseline runtime and source must be supplied together")
    if args.timeout < 1 or args.trials < 1 or not args.ranks or (not paired and args.ranks[0] != 1) or any(p < 1 for p in args.ranks) or len(set(args.ranks)) != len(args.ranks):
        parser.error("positive timeout, trials and unique positive ranks are required; rank scaling starts at one")
    args.output.mkdir(parents=True, exist_ok=False)
    template = json.loads(args.reference_result.read_text())
    spec = template["case"]
    manifest = dict(template["settings"], cells=[spec])
    manifest["force_norm"] = "max_force_on_atom"
    # Rank scaling holds each process at one kernel worker and one BLAS thread.
    if not args.keep_thread_settings:
        manifest["kernel_threads"] = 1
        manifest["linalg_threads"] = 1
    manifest_path = args.output / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    workflow = args.output / "workflow"
    workflow_hashes = freeze_campaign_workflow(workflow)
    variants = [("corrected", args.runtime.resolve(), args.source.resolve())]
    if paired:
        variants.insert(0, ("baseline", args.baseline_runtime.resolve(), args.baseline_source.resolve()))
    environments = {}
    inputs = [args.reference_result, args.params, manifest_path, Path(__file__), Path(__file__).with_suffix(".sbatch")]
    for name, runtime, source in variants:
        environment = dict(os.environ, GPR_SOURCE_ROOT=str(source),
                           GPR_REPRO_ROOT=str(Path(__file__).resolve().parents[1]),
                           RGSADDLE_LIBRARY=str(runtime / "lib/librgsaddle.so"))
        runtime_paths = [runtime / "lib", Path(sys.prefix) / "lib",
                         Path(sysconfig.get_paths()["purelib"]) / "torch/lib"]
        environment["LD_LIBRARY_PATH"] = os.pathsep.join(map(str, runtime_paths)) + (
            os.pathsep + environment["LD_LIBRARY_PATH"] if environment.get("LD_LIBRARY_PATH") else "")
        environments[name] = environment
        inputs.append(runtime / "runtime.json")
        inputs += [source / "scripts" / script for script in
                   ("validate_saddle.py", "oracle_stencil.py", "rgpot_uma_calculator.py")]
        inputs.append(source / "subprojects/rgpot/CppCore/rgpot/rpc/Potentials.capnp")
    provenance = {"host": platform.node(), "platform": platform.platform(),
                  "cpu": subprocess.check_output(["lscpu"], text=True),
                  "cpu_affinity": sorted(os.sched_getaffinity(0)),
                  "input_sha256": {str(p.resolve()): digest(p) for p in inputs},
                  "workflow_sha256": workflow_hashes, "trials": args.trials,
                  "ranks": args.ranks, "stage_timeout_s": args.timeout, "cpu_list": args.cpu_list, "oracle_model_sha256": digest(args.data / spec["model"]),
                  "threads": {key: manifest.get(key, 1) for key in ("kernel_threads", "linalg_threads")},
                  "variants": {name: {"runtime": str(runtime), "source": str(source),
                    "environment": {key: environments[name].get(key) for key in
                    ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "GPR_GRADIENT_DENSE", "RGSADDLE_LIBRARY")}}
                    for name, runtime, source in variants}}
    (args.output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    samples = []
    calls_by_variant = {}
    for trial in range(args.trials):
        order = args.ranks if trial % 2 == 0 else list(reversed(args.ranks))
        for ranks in order:
            variant_order = variants if trial % 2 == 0 else list(reversed(variants))
            for name, runtime, source in variant_order:
                label = f"trial-{trial}-np{ranks}"
                if paired:
                    label += "-" + name
                directory = args.output / label
                command = [sys.executable, str(workflow / "umaRuns/workflow/scripts/run_native_case.py"),
                           "--index", "0", "--manifest", str(manifest_path), "--params", str(args.params),
                           "--data", str(args.data), "--build", str(runtime), "--output", str(directory),
                           "--mpi-ranks", str(ranks), "--timeout", str(args.timeout)]
                if args.cpu_list:
                    command += ["--mpi-cpu-list", args.cpu_list]
                started = time.monotonic()
                with (args.output / (label + ".log")).open("w") as log:
                    process = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=environments[name])
                path = directory / spec["set"] / spec["label"] / "result.json"
                result = json.loads(path.read_text()) if path.exists() else {}
                sample = {"variant": name, "ranks": ranks, "trial": trial, "returncode": process.returncode,
                          "process_wall_s": time.monotonic() - started, "command": command,
                          "result": str(path), "result_sha256": digest(path) if path.exists() else None}
                samples.append(sample)
                (args.output / "samples.json").write_text(json.dumps(samples, indent=2) + "\n")
                if process.returncode or not result.get("passed") or result.get("reused_band"):
                    raise RuntimeError(f"fresh pipeline failed: {path}")
                calls = tuple(result[k] for k in ("search_calls", "validation_calls", "total_oracle_calls"))
                baseline_calls = calls_by_variant.setdefault(name, calls)
                if calls != baseline_calls:
                    raise RuntimeError(f"MPI work count changed: {baseline_calls} versus {calls}; {path}")
                sample.update({k: result[k] for k in ("search_wall_s", "pipeline_wall_s", "search_calls", "validation_calls", "total_oracle_calls")})
                sample["validation_wall_s"] = result["validation_run"]["wall_s"]
                sample["force_eV_per_A"] = result["validation"]["max_force_eV_per_A"]
                sample["energy_eV"] = result["validation"]["energy_eV"]
                sample["frequencies_cm_inv"] = result["validation"]["vibrational_frequencies_cm_inv"]
                (args.output / "samples.json").write_text(json.dumps(samples, indent=2) + "\n")
                print(json.dumps({k: sample[k] for k in ("variant", "ranks", "trial", "pipeline_wall_s", "search_calls", "total_oracle_calls")}), flush=True)
    summaries = []
    for name, _, _ in variants:
        variant_summaries = []
        for ranks in args.ranks:
            rows = [r for r in samples if r["ranks"] == ranks and r["variant"] == name]
            row = {"variant": name, "ranks": ranks}
            for phase in ("process", "pipeline", "search", "validation"):
                times = [s[f"{phase}_wall_s"] for s in rows]
                row[f"{phase}_seconds"] = times
                row[f"{phase}_median_seconds"] = statistics.median(times)
                row[f"{phase}_min_seconds"] = min(times)
                row[f"{phase}_max_seconds"] = max(times)
                baseline = row[f"{phase}_median_seconds"] if ranks == args.ranks[0] else variant_summaries[0][f"{phase}_median_seconds"]
                row[f"{phase}_speedup"] = baseline / row[f"{phase}_median_seconds"]
                row[f"{phase}_efficiency"] = row[f"{phase}_speedup"] * args.ranks[0] / ranks
            variant_summaries.append(row)
            summaries.append(row)
    for path, expected in provenance["input_sha256"].items():
        if digest(path) != expected:
            raise RuntimeError(f"input changed during measurements: {path}")
    comparison = None
    if paired:
        old, new = calls_by_variant['baseline'], calls_by_variant['corrected']
        comparison = {"baseline_calls": old, "corrected_calls": new,
                      "no_call_regression": all(after <= before for before, after in zip(old, new)),
                      "pipeline_median_ratios": {str(ranks): next(row['pipeline_median_seconds'] for row in summaries if row['variant'] == 'corrected' and row['ranks'] == ranks) / next(row['pipeline_median_seconds'] for row in summaries if row['variant'] == 'baseline' and row['ranks'] == ranks) for ranks in args.ranks}}
    baseline_calls = calls_by_variant['corrected']
    result = {"all_passed": comparison is None or comparison["no_call_regression"], "comparison": comparison, "fresh_searches": len(samples), "work_count_invariant": True,
              "search_calls": baseline_calls[0], "validation_calls": baseline_calls[1],
              "total_oracle_calls": baseline_calls[2], "samples": samples, "summaries": summaries}
    (args.output / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    if comparison and not comparison['no_call_regression']:
        raise RuntimeError('paired pipeline force calls regressed; see summary.json')


if __name__ == "__main__":
    main()
