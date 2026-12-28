"""Measure the native distributed GP benchmark from a pinned build record."""

import argparse
import hashlib
from itertools import product
import json
import os
from pathlib import Path
import subprocess
import sys
import tomllib
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "umaRuns/workflow/scripts"))
from native_launch import native_command


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def validate_rows(rows, layout, size, modes, reference, panel_group=None):
    nodes, ranks, threads = layout
    if [row["mode"] for row in rows] != modes:
        raise ValueError("native benchmark did not return every requested arithmetic")
    for row in rows:
        if panel_group is not None and row.get("panel_group") != panel_group:
            raise ValueError("native panel schedule differs from the requested group")
        if (row["nodes"], row["nprocs"], row["threads"], row["n"]) != (nodes, ranks, threads, size):
            raise ValueError("measured process placement differs from the requested layout")
        if not row["finite_results"] or row["within_tolerance"] is False:
            raise ValueError("native numerical comparison failed")
        if "hash_covariance" in row or "hash_rhs" in row:
            if not row.get("hash_covariance") or not row.get("hash_rhs"):
                raise ValueError("native benchmark has an incomplete input identity")
            key = ("inputs", size, row["nb"])
            inputs = (row["hash_covariance"], row["hash_rhs"])
            if key in reference and inputs != reference[key]:
                raise ValueError("native input matrices differ across modes or layouts")
            reference[key] = inputs
        if row["mode"] == "reproducible":
            key = (size, row["nb"], row["product"])
            bits = tuple(row[name] for name in ("hash_L", "hash_X", "logdet_bits", "trace_bits"))
            if key in reference and bits != reference[key]:
                raise ValueError("reproducible arithmetic differs across layouts or repetitions")
            reference[key] = bits


def kernel_arguments(plan, panel_group=None):
    """Keep native covariance parameters explicit in the recorded plan."""
    allowed = {'dim', 'lengthscale', 'signal', 'noise', 'seed'}
    kernel = plan.get('kernel', {})
    if kernel.keys() - allowed:
        raise ValueError('unknown native covariance parameter')
    arguments = [item for key, value in sorted(kernel.items())
                 for item in ('--' + key, str(value))]
    if plan.get('training_product'):
        arguments.extend(('--training-product', plan['training_product']))
    if panel_group is not None:
        arguments.extend(('--panel-group', str(panel_group)))
    return arguments


def panel_groups(plan):
    groups = plan.get('panel_groups', [None])
    if groups == [None] and 'panel_groups' not in plan:
        return groups
    if not groups or any(type(group) is not int or group < 1 for group in groups):
        raise ValueError('panel groups must be positive integers')
    if len(set(groups)) != len(groups):
        raise ValueError('panel groups must be distinct')
    return groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-record", type=Path, required=True)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not os.environ.get("SLURM_JOB_ID"):
        parser.error("measurements require an allocated Slurm job")
    build = json.loads(args.build_record.read_text())
    with args.plan.open("rb") as stream:
        plan = tomllib.load(stream)
    source = Path(build["worktree"])
    revision = subprocess.check_output(["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip()
    dirty = subprocess.check_output(["git", "-C", str(source), "status", "--porcelain", "--untracked-files=no"], text=True)
    if revision != build["revision"] or dirty:
        raise ValueError("source differs from the pinned build record")
    binary = Path(build["build_dir"]) / "benchmarks/bench_distributed_gp"
    args.output.mkdir(parents=True, exist_ok=True)
    metadata = {"build": build, "plan": plan, "plan_sha256": digest(args.plan),
                "binary": str(binary), "binary_sha256": digest(binary),
                "library_sha256": digest(Path(build["build_dir"]) / "libgpr_optim.so"),
                "slurm_job_id": os.environ["SLURM_JOB_ID"], "runs": []}
    if plan["repetitions"] < 1 or not plan["layouts"] or not plan["modes"]:
        raise ValueError("the scaling plan must request repetitions, layouts and arithmetics")
    for profile in plan.get("profiles", []):
        if profile != "talp":
            raise ValueError("the scaling profile must be talp")
        library = Path(os.environ["GPR_TALP_LIBRARY"]).resolve(strict=True)
        metadata["talp_library"] = str(library)
        metadata["talp_sha256"] = digest(library)
    record_path = args.output / "measurements.json"
    reference = {}
    base_ranks = plan["layouts"][0][1]
    modes = plan["modes"]
    groups = panel_groups(plan)
    os.environ.pop("GPR_NATIVE_PROFILE", None)
    for repetition in range(plan["repetitions"]):
        layouts = plan["layouts"] if repetition % 2 == 0 else list(reversed(plan["layouts"]))
        for family in plan["families"]:
            for layout, panel_group in product(layouts, groups if repetition % 2 == 0 else reversed(groups)):
                nodes, ranks, threads = layout
                if family == "strong":
                    size = plan["size"]
                elif family == "weak_factor":
                    # n^3/ranks stays fixed, rounded to the nearest tile.
                    size = plan["block"] * round(plan["size"] * (ranks / base_ranks) ** (1 / 3) / plan["block"])
                else:
                    raise ValueError("unknown scaling family: " + family)
                name = f"{family}-n{nodes}-r{ranks}-t{threads}-rep{repetition + 1}"
                if panel_group is not None:
                    name += f"-g{panel_group}"
                work = args.output / name
                work.mkdir(exist_ok=False)
                rows_path = work / "native.jsonl"
                launcher = SimpleNamespace(mpi_launcher="srun", mpi_ranks=ranks,
                                           mpi_nodes=nodes, threads_per_rank=threads)
                command = native_command(launcher, [str(binary), "--n", str(size),
                    "--nb", str(plan["block"]), "--threads", str(threads),
                    "--rhs", str(plan["rhs"]), "--trace-cols", str(plan["trace_cols"]),
                    "--reps", "3", "--linalg-mode", ",".join(modes),
                    *kernel_arguments(plan, panel_group),
                    "--label", name, "--json", str(rows_path)])
                run = {"name": name, "family": family, "layout": layout, "n": size,
                       "panel_group": panel_group,
                       "factor_work_per_rank": size ** 3 / (3 * ranks),
                       "matrix_entries_per_rank": size ** 2 / ranks,
                       "command": command}
                metadata["runs"].append(run)
                record_path.write_text(json.dumps(metadata, indent=2) + "\n")
                with (work / "run.log").open("w") as log:
                    result = subprocess.run(command, cwd=work, stdout=log, stderr=subprocess.STDOUT)
                run["exit_code"] = result.returncode
                record_path.write_text(json.dumps(metadata, indent=2) + "\n")
                result.check_returncode()
                rows = [json.loads(line) for line in rows_path.read_text().splitlines()]
                validate_rows(rows, layout, size, modes, reference, panel_group)
                run["numerics_validated"] = True
                record_path.write_text(json.dumps(metadata, indent=2) + "\n")
                print(name, "validated", flush=True)


    # Profiling has separate invocations, outside the uninstrumented series.
    for profile in plan.get("profiles", []):
        for layout, panel_group in product((plan["layouts"][0], plan["layouts"][-1]), groups):
            nodes, ranks, threads = layout
            name = f"{profile}-n{nodes}-r{ranks}-t{threads}"
            if panel_group is not None:
                name += f"-g{panel_group}"
            work = args.output / name
            work.mkdir(exist_ok=False)
            rows_path = work / "native.jsonl"
            os.environ["GPR_NATIVE_PROFILE"] = profile
            launcher = SimpleNamespace(mpi_launcher="srun", mpi_ranks=ranks,
                                       mpi_nodes=nodes, threads_per_rank=threads)
            command = native_command(launcher, [str(binary), "--n", str(plan["size"]),
                "--nb", str(plan["block"]), "--threads", str(threads),
                "--rhs", str(plan["rhs"]), "--trace-cols", str(plan["trace_cols"]),
                "--reps", "3", "--linalg-mode", ",".join(modes),
                    *kernel_arguments(plan, panel_group),
                "--label", name, "--json", str(rows_path)])
            run = {"name": name, "profile": profile, "layout": layout,
                   "panel_group": panel_group, "command": command}
            metadata["runs"].append(run)
            record_path.write_text(json.dumps(metadata, indent=2) + "\n")
            with (work / "run.log").open("w") as log:
                result = subprocess.run(command, cwd=work, stdout=log, stderr=subprocess.STDOUT)
            run["exit_code"] = result.returncode
            record_path.write_text(json.dumps(metadata, indent=2) + "\n")
            result.check_returncode()
            rows = [json.loads(line) for line in rows_path.read_text().splitlines()]
            validate_rows(rows, layout, plan["size"], modes, reference, panel_group)
            report = work / "bench_distributed_gp-talp.json"
            if not report.is_file():
                raise RuntimeError("the profiler did not produce its POP report")
            run["profile_report"] = str(report)
            run["profile_sha256"] = digest(report)
            run["numerics_validated"] = True
            record_path.write_text(json.dumps(metadata, indent=2) + "\n")
            print(name, "validated", flush=True)


if __name__ == "__main__":
    main()
