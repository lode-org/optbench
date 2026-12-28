#!/usr/bin/env python3
"""Launch native benchmark cells against immutable source, runtime, and settings."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
import os
import shutil
from pathlib import Path
import subprocess
import sys

sys.path.insert(
    0, str(Path(__file__).resolve().parents[1] / "umaRuns/workflow/scripts")
)
from native_inputs import validate_native_inputs, environment_gpu_arguments, training_product_arguments
sys.path.insert(0, str(Path(__file__).resolve().parent))
from runtime_cli import CliError, check_extra_arguments, provider_environment, verify_runtime, with_extra_arguments
from source_wraps import DEFAULT_WRAPS, WrapError, ensure as ensure_source_wraps



def freeze_campaign_workflow(destination: Path) -> dict[str, str]:
    source = Path(__file__).resolve().parents[1]
    files = (
        "scripts/launch_native_campaign.py",
        "scripts/native_campaign.sbatch",
        "scripts/native_cell.py",
        "scripts/native_gpu_environment.sh",
        "scripts/capture_native_gpu.py",
        "analysis/audit_soft_saddle.py",
        "analysis/replay_observation_archive.py",
        "umaRuns/workflow/scripts/run_native_case.py",
        "umaRuns/workflow/scripts/native_acceptance.py",
        "umaRuns/workflow/scripts/native_oracle_cost.py",
        "umaRuns/workflow/scripts/con_positions.py",
        "umaRuns/workflow/scripts/native_inputs.py",
        "umaRuns/workflow/scripts/native_launch.py",
        "umaRuns/workflow/scripts/mlflow_track.py",
    )
    contents = {name: (source / name).read_bytes() for name in files}
    for name, data in contents.items():
        target = destination / name
        if target.exists() and target.read_bytes() != data:
            raise ValueError(f"campaign workflow differs: {name}")
    for name, data in contents.items():
        target = destination / name
        if not target.exists():
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
    return {name: hashlib.sha256(data).hexdigest()
            for name, data in contents.items()}


BAND_INDEPENDENT_SETTINGS = {
    "dimer_kappa_beta", "dimer_training_product_gpu",
    "dimer_hyperparameter_mode", "dimer_seed_noise", "dimer_hssvd",
    "dimer_analytic_curvature", "dimer_project_rotations", "dimer_extra_args",
    "reference_energy_rule", "identity_energy_tolerance",
}


def band_search_settings(settings: dict) -> dict:
    """Compare the settings that can affect the measured band seed."""
    selected = {key: value for key, value in settings.items()
                if key not in BAND_INDEPENDENT_SETTINGS and key != "cells"}
    selected.setdefault("birkholz_method", "gprd")
    return selected



def reused_band_inputs(saved: dict, data: Path) -> dict[str, str]:
    """Validate molecular inputs by their data-relative names and content."""
    spec = saved["case"]
    names = [spec["model"], str(Path(spec["endpoints"]) / "reactant.con"),
             str(Path(spec["endpoints"]) / "product.con")]
    if saved["settings"].get("pair_environment_types", True) and spec.get("environment_types"):
        names.append(spec["environment_types"])
    verified = {}
    for name in names:
        suffix = ("data", *Path(name).parts)
        checksums = [value for path, value in saved["inputs"].items()
                     if Path(path).parts[-len(suffix):] == suffix]
        if len(checksums) != 1:
            raise ValueError(f"band input provenance is missing or ambiguous: {name}")
        target = data / name
        with target.open("rb") as stream:
            checksum = hashlib.file_digest(stream, "sha256").hexdigest()
        if checksum != checksums[0]:
            raise ValueError(f"band input changed: {name}")
        verified[str(target)] = checksum
    return verified


def reuse_bands(source: Path, destination: Path, manifest: dict, indices: list[int],
                data: Path):
    """Copy completed molecular band seeds with their original cost and provenance."""
    settings = {key: value for key, value in manifest.items() if key != "cells"}
    band_settings = band_search_settings(settings)
    candidates = []
    for index in indices:
        spec = manifest["cells"][index]
        if spec["set"] != "birkholz":
            raise ValueError("band reuse requires the standalone molecular dimer protocol")
        cell = source / spec["set"] / spec["label"]
        result = cell / "result.json"
        if not result.is_file():
            continue
        raw = result.read_bytes()
        saved = json.loads(raw)
        band = saved.get("band", {})
        if band.get("peak") is None or not band.get("calls_complete", False):
            continue
        if saved["case"] != spec or band_settings != band_search_settings(saved["settings"]):
            raise ValueError(f"band reuse inputs or settings differ: {spec['label']}")
        if (band.get("returncode") not in (0, 2)
                or band.get("index_escape_dimer_used")
                or band.get("off_path_dimer_used")):
            raise ValueError(f"band seed includes an incompatible dimer stage: {spec['label']}")
        required = ("band.h5", "gprn.log", "obs-archive/kernel.txt")
        if not all((cell / "band" / name).is_file() for name in required):
            raise ValueError(f"band seed artifacts are incomplete: {spec['label']}")
        target = destination / spec["set"] / spec["label"]
        if target.exists():
            raise FileExistsError(target)
        record = {key: saved[key] for key in ("case", "execution", "band", "method")}
        record["inputs"] = reused_band_inputs(saved, data)
        record.update(settings=settings, passed=False, status="seeded",
                      pipeline_wall_s=band["wall_s"])
        record["band_reuse"] = {
            "source_result": str(result),
            "source_result_sha256": hashlib.sha256(raw).hexdigest(),
            "source_revision": saved["runtime"]["source_revision"],
            "source_execution": saved.get("band_reuse", {}).get(
                "source_execution", saved["execution"]),
            "source_inputs": saved["inputs"],
            "artifacts_sha256": {
                str(path.relative_to(cell)): hashlib.sha256(path.read_bytes()).hexdigest()
                for path in sorted((cell / "band").rglob("*")) if path.is_file()
            },
        }
        candidates.append((cell, target, record))
    for cell, target, record in candidates:
        target.mkdir(parents=True)
        shutil.copytree(cell / "band", target / "band")
        (target / "result.json").write_text(json.dumps(record, indent=2) + "\n")
    return [target.name for _, target, _ in candidates]


def live_launches(output: Path) -> list[str]:
    """Jobs recorded in this output directory that Slurm still lists."""
    jobs = []
    for record in sorted(output.glob("launch-*.json")):
        try:
            job = str(json.loads(record.read_text())["job"])
        except (OSError, ValueError, KeyError):
            continue
        queue = subprocess.run(
            ["squeue", "-h", "-j", job, "-o", "%i"],
            capture_output=True, text=True, check=False,
        )
        if queue.returncode == 0 and queue.stdout.strip():
            jobs.append(job)
    return jobs


PLAN_ENVIRONMENT = (
    "UCX_MODULE_DIR", "IBV_DRIVERS", "RDMAV_DRIVERS",
    "GPR_REPRO_ROOT", "GPR_WORKFLOW_ROOT", "GPR_SOURCE_ROOT", "GPR_BUILD_DIR",
    "GPR_ENV_PREFIX", "GPR_CAMPAIGN_OUTPUT", "GPR_CAMPAIGN_MANIFEST",
    "GPR_CAMPAIGN_PARAMS", "RGSADDLE_LIBRARY", "GPR_MPI_RANKS", "GPR_MPI_LAUNCHER", "GPR_GPU_PREFIX",
    "GPR_ENVIRONMENT_GPU_LIBRARY", "GPR_KERNEL_FLOAT_LIB", "GPR_TRAINING_PRODUCT_LIB",
    "GPR_NATIVE_PROFILE", "GPR_TALP_LIBRARY", "GPR_NSYS_EXECUTABLE", "GPR_MPIP_LIBRARY", "MPIP", "GPR_PERF_EXECUTABLE",
)


REPRO_KEYS = ("repro_revision", "repro_tree_clean", "repro_dirty_allowed",
              "repro_campaign", "repro_source_archive")


def repro_state(repro: Path, archive: Path | None = None) -> dict:
    """Record a Git checkout or a reproducer verified against an explicit archive."""
    if archive is not None:
        from package_native_runtime import require_commit_id
        from stage_native_source import archive_provenance, verify

        archive = Path(archive).resolve()
        revision = require_commit_id(archive_provenance(archive).get("source_revision", ""))
        expected = os.environ.get("GPR_REPRO_REVISION")
        if expected is not None and revision != expected:
            raise ValueError("reproducer archive revision does not match GPR_REPRO_REVISION")
        if verify(archive, repro) == 0:
            raise ValueError("reproducer archive contains no files")
        with archive.open("rb") as stream:
            checksum = hashlib.file_digest(stream, "sha256").hexdigest()
        return {
            "repro_revision": revision,
            "repro_tree_clean": True,
            "repro_dirty_allowed": False,
            "repro_campaign": os.environ.get("GPR_CAMPAIGN"),
            "repro_source_archive": {"path": str(archive), "sha256": checksum},
        }
    def git(*argv):
        done = subprocess.run(["git", "-C", str(repro), *argv], capture_output=True, text=True)
        return done.stdout.strip() if done.returncode == 0 else None
    revision = git("rev-parse", "HEAD")
    status = git("status", "--porcelain", "--untracked-files=no")
    return {
        "repro_revision": revision,
        "repro_tree_clean": None if status is None else status == "",
        "repro_dirty_allowed": os.environ.get("GPR_REPRO_DIRTY_ALLOWED") == "1",
        "repro_campaign": os.environ.get("GPR_CAMPAIGN"),
    }


# Imported from the source checkout after the drivers are packaged.
# A descendant may change these and no compiled input.
LIVE_CALCULATOR_FILES = frozenset({
    "scripts/rgpot_uma_calculator.py",
    "python/tests/test_uma_engine_import.py",
})


def source_matches_runtime(source: Path, recorded: str | None,
                           source_archive: Path | None = None) -> str:
    """Return HEAD when it is the revision recorded in runtime.json.

    The reference calculator is loaded from this checkout and is not linked
    into gprn or gprd. A descendant of the packaged revision may change that
    file and its test. Any other difference is refused.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from package_native_runtime import checkout_commit
    head = checkout_commit(source, source_archive)
    if recorded == head:
        return head
    if source_archive is not None:
        raise ValueError(
            f"runtime source_revision {recorded} is not the source checkout {head}"
        )
    ancestor = subprocess.run(
        ["git", "-C", str(source), "merge-base", "--is-ancestor",
         recorded or "", head],
        capture_output=True, text=True,
    )
    names: list[str] = []
    if ancestor.returncode == 0:
        names = subprocess.check_output(
            ["git", "-C", str(source), "diff", "--name-only", recorded, head],
            text=True,
        ).split()
    if (ancestor.returncode != 0 or not names
            or set(names) - LIVE_CALCULATOR_FILES):
        raise ValueError(
            f"runtime source_revision {recorded} is not the source checkout {head}"
        )
    return head


def launch_record(plan: dict, exclusive: bool, submitted: str) -> dict:
    """The launch record of a board run one job per cell, from its plan."""
    environment = plan["environment"]
    record = {
        "job": "snakemake",
        "workflow_files_sha256": plan["workflow_files_sha256"],
        "source_revision": plan["source_revision"],
        "source_archive": plan.get("source_archive"),
        "source_wraps": plan.get("source_wraps", []),
        "runtime_check": plan.get("runtime_check"),
        "runtime_sha256": plan["runtime_sha256"],
        "manifest_sha256": plan["manifest_sha256"],
        "params_sha256": plan["params_sha256"],
        "set": plan["set"],
        "labels": plan["labels"],
        "reused_bands": plan["reused_bands"],
        "command": ["scripts/native_cell.py", "one job per cell"],
        "gpu_prefix": environment.get("GPR_GPU_PREFIX"),
        "environment_gpu_library": environment.get("GPR_ENVIRONMENT_GPU_LIBRARY"),
        "predict_product_library": environment.get("GPR_KERNEL_FLOAT_LIB"),
        "training_product_library": environment.get("GPR_TRAINING_PRODUCT_LIB"),
        "mpi_ranks": plan["mpi_ranks"],
        "mpi_launcher": environment.get("GPR_MPI_LAUNCHER", "auto"),
        "cpu_slots_per_rank": plan["cpu_slots_per_rank"],
        "exclusive": exclusive,
        "after_any": [],
        "stage_timeout_s": plan["stage_timeout_s"],
        "case_timeout_s": plan["case_timeout_s"],
        "submitted_utc": submitted,
        **{key: plan[key] for key in REPRO_KEYS if key in plan},
    }
    if "source_checkout" in plan:
        record["source_checkout"] = plan["source_checkout"]
    return record


def write_plan(args, environment, indices, manifest, workflow, workflow_hashes,
               runtime, runtime_path, manifest_bytes, params_bytes, labels, reused,
               source_wraps=(), runtime_check=None, repro_provenance=None,
               source_checkout=None):
    """Record what one cell job needs, so a scheduler can run cells one by one.

    The plan carries the environment the batch script reads, the cell index of
    every label, and the hashes of every frozen input. native_cell.py reads it;
    nothing here talks to Slurm.
    """
    if repro_provenance is None:
        repro_provenance = repro_state(args.repro, getattr(args, "repro_source_archive", None))
    source_archive = None
    archive = getattr(args, "source_archive", None)
    if archive is not None:
        with archive.open("rb") as stream:
            source_archive = {
                "path": str(archive.resolve()),
                "sha256": hashlib.file_digest(stream, "sha256").hexdigest(),
            }
    plan = {
        "set": args.set,
        "labels": labels,
        "cell_index": {manifest["cells"][i]["label"]: i for i in indices},
        "environment": {k: environment[k] for k in PLAN_ENVIRONMENT if k in environment},
        "workflow": str(workflow),
        "workflow_files_sha256": workflow_hashes,
        "source_revision": runtime["source_revision"],
        "source_archive": source_archive,
        "source_wraps": list(source_wraps),
        "runtime_check": runtime_check,
        **repro_provenance,
        "runtime_sha256": hashlib.sha256(runtime_path.read_bytes()).hexdigest(),
        "manifest_sha256": hashlib.sha256(manifest_bytes).hexdigest(),
        "params_sha256": hashlib.sha256(params_bytes).hexdigest(),
        "reused_bands": reused,
        "mpi_ranks": args.mpi_ranks,
        "mpi_launcher": environment.get("GPR_MPI_LAUNCHER", "auto"),
        "cpu_slots_per_rank": args.cpu_slots_per_rank,
        "stage_timeout_s": int(environment.get("GPR_STAGE_TIMEOUT", 14400)),
        "case_timeout_s": int(environment.get("GPR_CASE_TIMEOUT", 0)),
    }
    if source_checkout is not None:
        plan["source_checkout"] = source_checkout
    (args.output / "plan.json").write_text(json.dumps(plan, indent=2) + "\n")
    # The analysis and packaging tools read launch-*.json; a board run by a
    # scheduler carries the same record, with the scheduler as its job.
    launch = launch_record(plan, args.exclusive, datetime.now(timezone.utc).isoformat())
    (args.output / "launch-snakemake.json").write_text(json.dumps(launch, indent=2) + "\n")
    print(json.dumps(plan))


def require_kappa_dimer_support(manifest, runtime):
    """Refuse a positive dimer_kappa_beta when a driver lacks the symbol."""
    if manifest.get("dimer_kappa_beta", 0) > 0:
        for program in ("gprn", "gprd", "rgsaddle"):
            if not runtime.get("capabilities", {}).get(program, {}).get(
                    "kappa_dimer", False):
                raise ValueError(f"{program} runtime does not support kappa dimer")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repro", type=Path, required=True)
    parser.add_argument(
        "--repro-source-archive", type=Path,
        help="verify staged reproducer files and revision against an explicit archive",
    )
    parser.add_argument(
        "--manifest", type=Path,
        help="frozen campaign settings; defaults to the repository campaign manifest",
    )
    parser.add_argument(
        "--reference-energy-rule", choices=["diagnostic", "upper_bound"],
        help="select the final saddle reference-energy acceptance rule",
    )
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument(
        "--source-archive", type=Path,
        help="verify a staged git archive against every archived source file",
    )
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument(
        "--dimer-params", type=Path,
        help="gprd parameter file; defaults to umaRuns/params/birkholz_dimer.toml")
    parser.add_argument(
        "--gpu-prefix",
        type=Path,
        help="CUDA runtime directory; allocate one GPU per case",
    )
    parser.add_argument("--training-product-gpu", action=argparse.BooleanOptionalAction,
                        help="use the packaged Scheme II library for training products")
    parser.add_argument("--dimer-training-product-gpu", action=argparse.BooleanOptionalAction,
                        help="override Scheme II training for the standalone dimer stage")
    parser.add_argument(
        "--predict-product-gpu", action="store_true",
        help="allocate one GPU and record the packaged prediction-product library",
    )
    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="campaign root; the runner adds the dataset and case directories",
    )
    parser.add_argument("--partition",
                        help="Slurm partition; required unless --prepare-only")
    parser.add_argument("--wall-time", default="02:00:00",
                        help="Slurm allocation limit, including setup and validation")
    parser.add_argument("--set", choices=["baker", "birkholz"], required=True)
    parser.add_argument("--labels", nargs="*")
    parser.add_argument(
        "--birkholz-method", choices=["gprd", "ocineb"],
        help="standalone GPRD from a band seed, or the native OCINEB pipeline",
    )
    parser.add_argument(
        "--dimer-seed-directory", type=Path,
        help="directory relative to data containing one supplied dimer seed per cell",
    )
    parser.add_argument(
        "--reuse-bands-from", type=Path,
        help="reuse completed standalone-dimer band seeds and retain their original provenance",
    )
    parser.add_argument(
        "--band-mode",
        choices=["standard", "gp_oie", "gp_aie"],
        help="override the band method in the frozen campaign settings",
    )
    parser.add_argument(
        "--band-seed-iterations", type=int,
        help="hand a Birkholz seed to GPRD after this many band outer iterations",
    )
    parser.add_argument(
        "--band-convergence",
        choices=["ci", "path"],
        help="require only climbing-image or full-path convergence",
    )
    parser.add_argument(
        "--ci-index-certificate", action=argparse.BooleanOptionalAction, default=None,
        help="request index certification inside the native search",
    )
    parser.add_argument(
        "--band-midpoint-certificate", action=argparse.BooleanOptionalAction, default=None,
        help="request extra path-resolution measurements during the search",
    )
    parser.add_argument(
        "--band-certificate-force-scale", type=float,
        help="request an additional neighbouring-image force threshold in eV/A",
    )
    parser.add_argument(
        "--band-refinements", type=int,
        help="number of native band refinements allowed after a failed certificate",
    )
    parser.add_argument(
        "--dimer-kappa-beta", type=float,
        help="override the basin constraint length; zero selects the ordinary dimer",
    )
    parser.add_argument(
        "--sidpp-geodesic", action=argparse.BooleanOptionalAction, default=None,
        help="use geodesic path initialization and retract GP band trial steps",
    )
    for component in ("gp-manifold-chart", "gp-geodesic-prior", "gp-geodesic-image-prior"):
        parser.add_argument(
            f"--{component}", action=argparse.BooleanOptionalAction, default=None,
            help=f"select {component.removeprefix('gp-')} in the band GP covariance",
        )
    for stage in ("band", "dimer"):
        parser.add_argument(
            f"--{stage}-hssvd", action=argparse.BooleanOptionalAction, default=None,
            help=f"select HS-SVD or Cholesky conditioning for the {stage} GP",
        )
    for component in ("active-posterior", "environment-residuals"):
        parser.add_argument(
            f"--{component}", action=argparse.BooleanOptionalAction, default=None,
            help=f"select {component} in both native GP stages",
        )
    parser.add_argument(
        "--uncertainty-mode",
        choices=["map", "laplace", "laplace-slice", "eb", "svgd", "bma"],
        help="select predictive uncertainty for the band and inherited dimer GP",
    )
    parser.add_argument(
        "--dimer-uncertainty-mode",
        choices=["map", "laplace", "laplace-slice", "eb", "svgd", "bma"],
        help="override predictive uncertainty in standalone GPRD",
    )
    parser.add_argument(
        "--hyperparameter-mode",
        help="select the GP MAP minimizer; a separate dimer setting takes precedence",
    )
    parser.add_argument(
        "--dimer-hyperparameter-mode",
        help="override the GPRD MAP minimizer while keeping the band fit unchanged",
    )
    parser.add_argument(
        "--dimer-analytic-curvature", action=argparse.BooleanOptionalAction,
        default=None,
        help="use analytic GP curvature independently of covariance factorization",
    )
    parser.add_argument(
        "--band-use-mmf", action=argparse.BooleanOptionalAction, default=None,
        help="select off-path dimer handoff in the band, including single-ended seed preparation",
    )
    parser.add_argument(
        "--dimer-use-global-gp", action=argparse.BooleanOptionalAction, default=None,
        help="lease the global band GP or the eligible climbing-image GP for OCINEB",
    )
    parser.add_argument(
        "--gp-local-tier", action=argparse.BooleanOptionalAction, default=None,
        help="predict the band through its image-local GP neighborhoods",
    )
    parser.add_argument(
        "--baker-use-mmf", action=argparse.BooleanOptionalAction, default=None,
        help="select optional off-path dimer refinement for the Baker band",
    )
    parser.add_argument(
        "--gp-report-level", type=int,
        help="record GP fit diagnostics from both native search stages",
    )
    parser.add_argument(
        "--dimer-seed-noise", choices=["archive", "destination"],
        help="preserve the band likelihood noise or use the dimer configuration",
    )
    parser.add_argument(
        "--pair-environment-types", action=argparse.BooleanOptionalAction, default=None,
        help="use fine environment pair labels in the background GP; chemical/reactive types remain when false",
    )
    parser.add_argument(
        "--mmf-handoff-policy", choices=["auto", "adaptive", "gp-band-fallback"],
        help="select the native OCINEB dimer handoff policy",
    )
    parser.add_argument(
        "--gp-nonperiodic", action=argparse.BooleanOptionalAction, default=None,
        help="use isolated molecular GP geometry independently of the input box",
    )
    parser.add_argument(
        "--dimer-project-rotations", action=argparse.BooleanOptionalAction, default=None,
        help="exclude rigid rotations from measured dimer orientation searches",
    )
    parser.add_argument(
        "--dimer-index-recovery", action=argparse.BooleanOptionalAction, default=None,
        help="measure the Hessian index at a force-converged midpoint and leave a higher-index point",
    )
    parser.add_argument(
        "--gp-drift-budget", action=argparse.BooleanOptionalAction, default=None,
        help="bound each surrogate burst by accumulated displacement",
    )
    parser.add_argument(
        "--kernel-support-freezes-band", action=argparse.BooleanOptionalAction, default=None,
        help="stop the entire band when one image exhausts kernel support",
    )
    parser.add_argument("--max-running", type=int, default=4)
    parser.add_argument(
        "--band-arg", action="append", default=None, metavar="TOKEN",
        help="extra argument for gprn, one token per use, e.g. "
             "--band-arg=--oracle-path --band-arg=engine; written to the manifest "
             "(band_extra_args) and checked against the runtime",
    )
    parser.add_argument(
        "--dimer-arg", action="append", default=None, metavar="TOKEN",
        help="extra argument for gprd, as --band-arg (dimer_extra_args)",
    )
    parser.add_argument(
        "--runtime-archive-sha256", metavar="HEX",
        help="expected sha256 of <build>.tar.gz; the archive must also equal the directory",
    )
    parser.add_argument(
        "--require-flag", action="append", default=[], metavar="PROGRAM:FLAG",
        help="a flag the program's --help must list, e.g. gprn:--oracle-path",
    )
    parser.add_argument(
        "--forbid-flag", action="append", default=[], metavar="PROGRAM:FLAG",
        help="a flag the program's --help must not list (a runtime built from the wrong source)",
    )
    parser.add_argument(
        "--source-wrap", action="append", default=None, metavar="NAME",
        help="meson wrap of the source tree the campaign reads; checked at the "
             "revision its .wrap file names and fetched when absent "
             "(default: rgpot; repeatable)",
    )
    parser.add_argument(
        "--source-wrap-archive", action="append", default=[], metavar="NAME=PATH",
        help="verify every file of a staged dependency against a pinned Git archive",
    )
    parser.add_argument(
        "--prepare-only", action="store_true",
        help="validate, freeze the campaign inputs and write plan.json; submit "
             "nothing. The scheduler (Snakemake) then runs one cell per job "
             "through scripts/native_cell.py",
    )
    parser.add_argument(
        "--exclusive",
        action="store_true",
        help="reserve each node for this campaign cell",
    )
    parser.add_argument(
        "--after-any", nargs="+", type=int, help="start after these Slurm jobs finish"
    )
    parser.add_argument("--memory", default="16G")
    parser.add_argument(
        "--mpi-ranks",
        type=int,
        help="MPI ranks for both native search stages, including np=1",
    )
    parser.add_argument(
        "--cpu-slots-per-rank", type=int, default=1,
        help="scheduler CPUs allocated per rank, covering the selected kernel or BLAS threads",
    )
    parser.add_argument("--mpi-launcher", choices=("auto", "srun", "mpirun"),
                        default=os.environ.get("GPR_MPI_LAUNCHER", "auto"),
                        help="native MPI launcher; auto selects srun inside Slurm")
    parser.add_argument("--kernel-threads", type=int, help="kernel-block workers per rank")
    parser.add_argument("--environment-gpu", action=argparse.BooleanOptionalAction,
                        default=None, help="use the packaged stdpar environment kernel")
    args = parser.parse_args()
    if args.mpi_launcher not in ("auto", "srun", "mpirun"):
        parser.error("GPR_MPI_LAUNCHER must be auto, srun or mpirun")
    for field in ("repro", "source", "build", "prefix", "output"):
        setattr(args, field, getattr(args, field).resolve())
    if args.partition is None and not args.prepare_only:
        parser.error("--partition is required unless --prepare-only")
    if args.cpu_slots_per_rank < 1:
        parser.error("--cpu-slots-per-rank must be positive")
    if args.max_running < 1:
        parser.error("--max-running must be positive")
    if args.gp_report_level is not None and args.gp_report_level < 0:
        parser.error("--gp-report-level must be nonnegative")
    if args.mpi_ranks is not None and args.mpi_ranks < 1:
        parser.error("--mpi-ranks must be positive")
    if args.dimer_kappa_beta is not None and (
        not math.isfinite(args.dimer_kappa_beta) or args.dimer_kappa_beta < 0
    ):
        parser.error("--dimer-kappa-beta must be finite and nonnegative")
    repro_provenance = repro_state(args.repro, args.repro_source_archive)
    runtime_path = args.build / "runtime.json"
    runtime = json.loads(runtime_path.read_text())
    source_archive = None
    if args.source_archive is not None:
        with args.source_archive.open("rb") as stream:
            source_archive = {
                "path": str(args.source_archive.resolve()),
                "sha256": hashlib.file_digest(stream, "sha256").hexdigest(),
            }
    recorded = runtime.get("source_revision")
    head = source_matches_runtime(args.source, recorded, args.source_archive)
    source_checkout = head if head != recorded else None
    def flag_map(items):
        result = {}
        for item in items:
            program, _, flag = item.partition(":")
            if program not in ("gprn", "gprd") or not flag.startswith("--"):
                parser.error(f"expected PROGRAM:--flag with PROGRAM gprn or gprd, got {item!r}")
            result.setdefault(program, []).append(flag)
        return result

    try:
        runtime_check = verify_runtime(
            args.build, args.prefix, args.runtime_archive_sha256,
            flag_map(args.require_flag), flag_map(args.forbid_flag))
    except CliError as error:
        parser.error(str(error))
    try:
        wrap_archives = {}
        for item in args.source_wrap_archive:
            name, separator, path = item.partition("=")
            if not separator or not name or not path or name in wrap_archives:
                parser.error(f"expected one NAME=PATH per dependency archive, got {item!r}")
            wrap_archives[name] = Path(path)
        source_wraps = ensure_source_wraps(
            args.source, args.source_wrap or DEFAULT_WRAPS, archives=wrap_archives)
    except WrapError as error:
        parser.error(str(error))
    for path in (
        args.source / "schema/gprd_params.capnp",
        args.build / "gprn",
        args.build / "gprd",
        args.build / "lib/librgsaddle.so",
        args.prefix / "bin/python",
        args.source / "scripts/validate_saddle.py",
        args.source / "scripts/oracle_stencil.py",
        args.source / "subprojects/rgpot/CppCore/rgpot/rpc/Potentials.capnp",
        args.build / "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so",
    ):
        if not path.is_file():
            raise FileNotFoundError(path)
    source_manifest = (
        args.manifest.resolve() if args.manifest is not None
        else args.repro / "umaRuns/config/native_baker_birkholz.json"
    )
    manifest_bytes = source_manifest.read_bytes()
    manifest = json.loads(manifest_bytes)
    if args.dimer_seed_directory is not None:
        if args.set != "birkholz" or args.reuse_bands_from:
            parser.error("supplied seeds require Birkholz without band reuse")
        seed_root = (args.repro / "data" / args.dimer_seed_directory).resolve()
        relative_seed_root = seed_root.relative_to(args.repro / "data")
        for case in manifest["cells"]:
            if case["set"] != "birkholz":
                continue
            directory = relative_seed_root / case["label"]
            case["dimer_seed"] = {
                "directory": str(directory),
                "sha256": {name: hashlib.sha256((args.repro / "data" / directory / name).read_bytes()).hexdigest()
                           for name in ("pos.con", "direction.dat", "guess.json")},
            }
    if args.reference_energy_rule is not None:
        manifest["reference_energy_rule"] = args.reference_energy_rule

    if manifest.get("active_posterior", False):
        for program in ("gprn", "gprd"):
            if (
                not runtime.get("capabilities", {})
                .get(program, {})
                .get("active_posterior", False)
            ):
                raise ValueError(
                    f"{program} runtime does not support active posterior refits"
                )
    if args.gp_report_level is not None:
        manifest["gp_report_level"] = args.gp_report_level
    if args.dimer_seed_noise is not None:
        manifest["dimer_seed_noise"] = args.dimer_seed_noise
    if manifest.get("dimer_seed_noise") is not None:
        if manifest["dimer_seed_noise"] not in ("archive", "destination"):
            raise ValueError("invalid dimer likelihood noise policy")
        if not runtime.get("capabilities", {}).get("gprd", {}).get("seed_noise_policy", False):
            raise ValueError("gprd runtime does not support seed noise selection")
    if args.pair_environment_types is not None:
        manifest["pair_environment_types"] = args.pair_environment_types
    if args.mmf_handoff_policy is not None:
        manifest["mmf_handoff_policy"] = args.mmf_handoff_policy
    if manifest.get("mmf_handoff_policy") is not None:
        if not runtime.get("capabilities", {}).get("gprn", {}).get("mmf_handoff_policy", False):
            raise ValueError("gprn runtime does not support MMF handoff selection")
    if args.band_refinements is not None:
        if args.band_refinements < 0:
            parser.error("--band-refinements must be nonnegative")
        manifest["band_refinements"] = args.band_refinements
    if args.birkholz_method is not None:
        if args.set != "birkholz":
            parser.error("--birkholz-method applies to the Birkholz dataset")
        manifest["birkholz_method"] = args.birkholz_method
    if manifest.get("birkholz_method", "gprd") == "ocineb":
        if (args.reuse_bands_from is not None or args.dimer_seed_directory is not None
                or args.band_seed_iterations is not None
                or "band_seed_iterations" in manifest):
            parser.error("OCINEB runs its native band and dimer handoff together")
        if args.band_use_mmf is False:
            parser.error("OCINEB requires the native minimum-mode handoff")
        manifest["band_use_mmf"] = True
    if args.band_mode is not None:
        manifest["band_mode"] = args.band_mode
    if args.band_seed_iterations is not None:
        if args.set != "birkholz" or args.band_seed_iterations < 1:
            parser.error("--band-seed-iterations requires Birkholz and a positive count")
        manifest["band_seed_iterations"] = args.band_seed_iterations
    if args.band_convergence is not None:
        manifest["climbing_image_converged_only"] = args.band_convergence == "ci"
    manifest.setdefault("climbing_image_converged_only", True)
    manifest.setdefault("band_certificate_force_scale", 0.0)
    if args.band_certificate_force_scale is not None:
        if not math.isfinite(args.band_certificate_force_scale):
            parser.error("--band-certificate-force-scale must be finite")
        manifest["band_certificate_force_scale"] = args.band_certificate_force_scale
    for name in ("ci_index_certificate", "band_midpoint_certificate"):
        selected = getattr(args, name)
        if selected is not None:
            manifest[name] = selected
    if "band_midpoint_certificate" in manifest and not runtime.get(
        "capabilities", {}
    ).get("gprn", {}).get("band_midpoint_certificate", False):
        raise ValueError("gprn runtime cannot select midpoint certification")
    for name in ("gp_drift_budget", "kernel_support_freezes_band",
                 "dimer_use_global_gp", "gp_local_tier"):
        selected = getattr(args, name)
        if selected is not None:
            manifest[name] = selected
    if args.gp_nonperiodic is not None:
        manifest["gp_nonperiodic"] = args.gp_nonperiodic
    if manifest.get("gp_nonperiodic", False):
        for program in ("gprn", "gprd"):
            if not runtime.get("capabilities", {}).get(program, {}).get("nonperiodic_gp", False):
                raise ValueError(f"{program} runtime cannot select a nonperiodic GP")
    if args.dimer_project_rotations is not None:
        manifest["dimer_project_rotations"] = args.dimer_project_rotations
    if "dimer_project_rotations" in manifest:
        if not isinstance(manifest["dimer_project_rotations"], bool):
            raise ValueError("dimer_project_rotations must be boolean")
        if not runtime.get("capabilities", {}).get("gprd", {}).get("dimer_rotation_projection", False):
            raise ValueError("gprd runtime cannot select rigid rotation projection")
    if args.dimer_kappa_beta is not None:
        manifest["dimer_kappa_beta"] = args.dimer_kappa_beta
    if args.sidpp_geodesic is not None:
        manifest["sidpp_geodesic"] = args.sidpp_geodesic
    if args.dimer_index_recovery is not None:
        manifest["dimer_index_recovery"] = args.dimer_index_recovery
    if "dimer_index_recovery" in manifest:
        if not isinstance(manifest["dimer_index_recovery"], bool):
            raise ValueError("dimer_index_recovery must be boolean")
        if not runtime.get("capabilities", {}).get("gprd", {}).get(
            "dimer_index_recovery", False
        ):
            raise ValueError("gprd runtime cannot select in-search index recovery")
    for name in ("gp_manifold_chart", "gp_geodesic_prior", "gp_geodesic_image_prior"):
        selected = getattr(args, name)
        if selected is not None:
            manifest[name] = selected
        if name in manifest and not isinstance(manifest[name], bool):
            raise ValueError(f"{name} must be boolean")
        if manifest.get(name, False) and not runtime.get(
            "capabilities", {}
        ).get("gprn", {}).get(name, False):
            raise ValueError(f"gprn runtime does not support {name}")
    if args.environment_gpu is not None:
        manifest["environment_gpu"] = args.environment_gpu
    gpu_kernel = environment_gpu_arguments(runtime, manifest, args.build)
    if args.training_product_gpu is not None:
        manifest["training_product_gpu"] = args.training_product_gpu
    if args.dimer_training_product_gpu is not None:
        manifest["dimer_training_product_gpu"] = args.dimer_training_product_gpu
    training_kernel = training_product_arguments(runtime, manifest, args.build)
    if args.kernel_threads is not None:
        manifest["kernel_threads"] = args.kernel_threads
    kernel_threads = manifest.get("kernel_threads", 1)
    linalg_threads = manifest.get("linalg_threads", 1)
    if any(not isinstance(value, int) or isinstance(value, bool) or value < 1
           for value in (kernel_threads, linalg_threads)):
        parser.error("kernel_threads and linalg_threads must be positive integers")
    if kernel_threads > 1 and linalg_threads > 1:
        parser.error("parallel kernel blocks require linalg_threads=1")
    if max(kernel_threads, linalg_threads) > args.cpu_slots_per_rank:
        parser.error("thread count exceeds --cpu-slots-per-rank")
    if kernel_threads > 1:
        for program in ("gprn", "gprd"):
            if not runtime.get("capabilities", {}).get(program, {}).get("kernel_threads", False):
                raise ValueError(f"{program} runtime lacks parallel kernel support")
    for name in ("uncertainty_mode", "dimer_uncertainty_mode"):
        selected = getattr(args, name)
        if selected is not None:
            manifest[name] = selected
    from run_native_case import uncertainty_stage_args
    uncertainty_stage_args(manifest, "band")
    if args.hyperparameter_mode is not None:
        manifest["hyperparameter_mode"] = args.hyperparameter_mode
    if args.dimer_hyperparameter_mode is not None:
        manifest["dimer_hyperparameter_mode"] = args.dimer_hyperparameter_mode
    for name in ("band_hssvd", "dimer_hssvd", "dimer_analytic_curvature"):
        if getattr(args, name) is not None:
            manifest[name] = getattr(args, name)
        if name in manifest and not isinstance(manifest[name], bool):
            raise ValueError(f"{name} must be boolean")
    band_mmf = manifest.get("band_use_mmf", manifest.get("baker_use_mmf", False)
                            and args.set == "baker")
    if band_mmf and "dimer_analytic_curvature" in manifest:
        if not runtime.get("capabilities", {}).get("gprn", {}).get("analytic_curvature", False):
            raise ValueError("gprn runtime lacks independent analytic curvature selection")
    for name in ("active_posterior", "environment_residuals"):
        selected = getattr(args, name)
        if selected is not None:
            manifest[name] = selected
        if name in manifest and not isinstance(manifest[name], bool):
            raise ValueError(f"{name} must be boolean")
        if manifest.get(name, False):
            for program in ("gprn", "gprd"):
                if not runtime.get("capabilities", {}).get(program, {}).get(name, False):
                    raise ValueError(f"{program} runtime lacks {name} support")
    if args.band_use_mmf is not None:
        manifest["band_use_mmf"] = args.band_use_mmf
    if args.baker_use_mmf is not None:
        manifest["baker_use_mmf"] = args.baker_use_mmf
    require_kappa_dimer_support(manifest, runtime)
    manifest = with_extra_arguments(manifest, args.band_arg, args.dimer_arg)
    try:
        check_extra_arguments(manifest, args.build, args.prefix)
    except CliError as error:
        parser.error(str(error))
    manifest_bytes = (json.dumps(manifest, indent=2) + "\n").encode()
    available = {
        row["label"]: i
        for i, row in enumerate(manifest["cells"])
        if row["set"] == args.set
    }
    labels = args.labels or list(available)
    unknown = set(labels) - available.keys()
    if unknown:
        parser.error(f"unknown labels for {args.set}: {sorted(unknown)}")
    indices = sorted({available[label] for label in labels})
    validate_native_inputs(args.repro / "data", [manifest["cells"][i] for i in indices])
    args.output.mkdir(parents=True, exist_ok=True)
    live = [] if args.prepare_only else live_launches(args.output)
    if live:
        parser.error(
            f"{args.output} already carries live campaign jobs {', '.join(live)}; "
            "two arrays writing the same cells corrupt both"
        )
    (args.output / "logs").mkdir(exist_ok=True)
    saved_manifest = args.output / "campaign.json"
    if saved_manifest.exists():
        recorded_bytes = saved_manifest.read_bytes()
        if json.loads(recorded_bytes) != manifest:
            raise ValueError("campaign output contains different settings")
        manifest_bytes = recorded_bytes
    saved_manifest.write_bytes(manifest_bytes)
    params_path = (args.dimer_params.resolve() if args.dimer_params
                   else args.repro / "umaRuns/params/birkholz_dimer.toml")
    params_bytes = params_path.read_bytes()
    saved_params = args.output / "dimer.toml"
    if saved_params.exists() and saved_params.read_bytes() != params_bytes:
        raise ValueError("campaign output contains different dimer parameters")
    saved_params.write_bytes(params_bytes)
    reused = (reuse_bands(args.reuse_bands_from.resolve(), args.output, manifest, indices,
                          args.repro / "data")
              if args.reuse_bands_from else [])
    workflow = args.output / "workflow"
    workflow_hashes = freeze_campaign_workflow(workflow)
    environment = provider_environment(args.build, args.prefix, os.environ.copy())
    environment.pop("GPR_GPU_PREFIX", None)
    environment.pop("GPR_ENVIRONMENT_GPU_LIBRARY", None)
    environment.pop("GPR_KERNEL_FLOAT_LIB", None)
    environment.pop("GPR_TRAINING_PRODUCT_LIB", None)
    if training_kernel:
        environment["GPR_TRAINING_PRODUCT_LIB"] = training_kernel[1]
    if args.predict_product_gpu:
        relative = "lib/libscheme_ii_product.so"
        library = args.build / relative
        if relative not in runtime["files"] or not library.is_file():
            raise ValueError("prediction GPU requires the packaged libscheme_ii_product.so")
        environment["GPR_KERNEL_FLOAT_LIB"] = str(library)
    if gpu_kernel:
        environment["GPR_ENVIRONMENT_GPU_LIBRARY"] = gpu_kernel[1]
    environment["GPR_MPI_LAUNCHER"] = args.mpi_launcher
    environment.pop("GPR_MPI_RANKS", None)
    if args.mpi_ranks is not None:
        environment["GPR_MPI_RANKS"] = str(args.mpi_ranks)
    if args.gpu_prefix is not None:
        args.gpu_prefix = args.gpu_prefix.resolve()
        if not args.gpu_prefix.is_dir():
            raise FileNotFoundError(args.gpu_prefix)
        environment["GPR_GPU_PREFIX"] = str(args.gpu_prefix)
    environment.update(
        {
            "GPR_REPRO_ROOT": str(args.repro),
            "GPR_WORKFLOW_ROOT": str(workflow),
            "GPR_SOURCE_ROOT": str(args.source),
            "GPR_BUILD_DIR": str(args.build),
            "GPR_ENV_PREFIX": str(args.prefix),
            "GPR_CAMPAIGN_OUTPUT": str(args.output),
            "GPR_CAMPAIGN_MANIFEST": str(saved_manifest),
            "GPR_CAMPAIGN_PARAMS": str(saved_params),
            "RGSADDLE_LIBRARY": str(args.build / "lib/librgsaddle.so"),
        }
    )
    if args.prepare_only:
        write_plan(args, environment, indices, manifest, workflow, workflow_hashes,
                   runtime, runtime_path, manifest_bytes, params_bytes, labels, reused,
                   source_wraps, runtime_check, repro_provenance,
                   source_checkout=source_checkout)
        return
    command = [
        "sbatch",
        "--parsable",
        f"--partition={args.partition}",
        f"--time={args.wall_time}",
        "--array=" + ",".join(map(str, indices)) + f"%{args.max_running}",
        f"--mem={args.memory}",
        f"--ntasks={args.mpi_ranks or 1}",
        f"--cpus-per-task={args.cpu_slots_per_rank}",
        "--hint=nomultithread",
        "-o",
        str(args.output / "logs/%A_%a.log"),
        str(workflow / "scripts/native_campaign.sbatch"),
    ]
    if args.gpu_prefix is not None or gpu_kernel or training_kernel or args.predict_product_gpu:
        command.insert(2, "--gres=gpu:1")
    if args.exclusive:
        command.insert(2, "--exclusive")
    if args.after_any:
        command.insert(2, "--dependency=afterany:" + ":".join(map(str, args.after_any)))
    job = subprocess.check_output(command, env=environment, text=True).strip()
    launch = {
        "job": job,
        "workflow_files_sha256": workflow_hashes,
        "source_revision": runtime["source_revision"],
        "source_archive": source_archive,
        "source_wraps": source_wraps,
        "runtime_check": runtime_check,
        **repro_provenance,
        "runtime_sha256": hashlib.sha256(runtime_path.read_bytes()).hexdigest(),
        "manifest_sha256": hashlib.sha256(manifest_bytes).hexdigest(),
        "params_sha256": hashlib.sha256(params_bytes).hexdigest(),
        "set": args.set,
        "labels": labels,
        "reused_bands": reused,
        "command": command,
        "gpu_prefix": str(args.gpu_prefix) if args.gpu_prefix else None,
        "environment_gpu_library": gpu_kernel[1] if gpu_kernel else None,
        "predict_product_library": environment.get("GPR_KERNEL_FLOAT_LIB"),
        "training_product_library": environment.get("GPR_TRAINING_PRODUCT_LIB"),
        "mpi_ranks": args.mpi_ranks,
        "mpi_launcher": args.mpi_launcher,
        "cpu_slots_per_rank": args.cpu_slots_per_rank,
        "exclusive": args.exclusive,
        "after_any": args.after_any or [],
        "stage_timeout_s": int(environment.get("GPR_STAGE_TIMEOUT", 14400)),
        "case_timeout_s": int(environment.get("GPR_CASE_TIMEOUT", 0)),
        "submitted_utc": datetime.now(timezone.utc).isoformat(),
    }
    if source_checkout is not None:
        launch["source_checkout"] = source_checkout
    (args.output / f"launch-{job}.json").write_text(json.dumps(launch, indent=2) + "\n")
    print(json.dumps(launch))


if __name__ == "__main__":
    main()
