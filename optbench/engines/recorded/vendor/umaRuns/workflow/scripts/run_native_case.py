#!/usr/bin/env python3
"""Run and validate a native saddle search from deposited endpoints or a dimer seed."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import tomllib
import re
import signal
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from ase.io import read

WORKFLOW = Path(__file__).resolve().parents[3]
REPRO = Path(os.environ.get("GPR_REPRO_ROOT", WORKFLOW)).resolve()
sys.path.insert(0, str(WORKFLOW / "scripts"))
from build_validation_native import default_source_root  # noqa: E402

ROOT = Path(
    os.environ.get("GPR_SOURCE_ROOT") or default_source_root(WORKFLOW, REPRO)
).resolve()
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from native_acceptance import ACCEPTANCE_RULES, native_saddle_accepted
from native_oracle_cost import reconcile_evaluations
from native_launch import native_command, stage_timeout
from native_inputs import (
    prepare_resume_execution,
    validate_native_environment_model,
    verify_runtime_hashes,
)
from mlflow_track import read_identity


def anneal_stage_args(config, prefix=""):
    """Forward configured controls, with stage-specific keys taking precedence."""
    def value(name):
        return config.get(prefix + name, config.get(name))

    args = []
    subset = value("gp_variance_subset")
    if subset is not None:
        args += ["--gp-variance-subset", subset]
    stage = value("gp_anneal_stage")
    if stage is None:
        return args
    if not isinstance(stage, bool):
        raise ValueError("gp_anneal_stage must be boolean")
    args += ["--gp-anneal-stage", str(stage).lower()]
    for key in ("gp_anneal_budget", "gp_anneal_replicas", "gp_anneal_every"):
        selected = value(key)
        if selected is not None:
            args += ["--" + key.replace("_", "-"), selected]
    return args


def uncertainty_stage_args(config, stage):
    """Keep predictive uncertainty separate from its hyperparameter minimizer."""
    if stage not in {"band", "dimer"}:
        raise ValueError("unknown GP stage")
    band_mode = config.get("uncertainty_mode", "map")
    dimer_mode = config.get("dimer_uncertainty_mode", band_mode)
    choices = {"map", "laplace", "laplace-slice", "eb", "svgd", "bma"}
    if band_mode not in choices or dimer_mode not in choices:
        raise ValueError("unknown predictive uncertainty mode")
    if config.get("birkholz_method") == "ocineb" and dimer_mode != band_mode:
        raise ValueError("OCINEB leases one GP uncertainty mode for band and dimer")
    return ["--uncertainty-mode", dimer_mode if stage == "dimer" else band_mode]


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def dump_json(path, value):
    destination = Path(path)
    temporary = destination.with_suffix(destination.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    temporary.replace(destination)


def execute(argv, directory, name, timeout):
    argv = [str(value) for value in argv]
    dump_json(directory / f"{name}.argv.json", argv)
    start = time.monotonic()
    environment = os.environ.copy()
    if name in ("gprn", "gprd"):
        environment["GPR_TRAINING_AUDIT"] = str(directory / "training-audit.txt")
        driver_threads = os.environ.get("GPR_DRIVER_THREADS")
        if driver_threads:
            environment["OMP_NUM_THREADS"] = driver_threads
            environment["OPENBLAS_NUM_THREADS"] = driver_threads
            environment["FLEXIBLAS_NUM_THREADS"] = driver_threads
            environment["MKL_NUM_THREADS"] = driver_threads
            environment["KOKKOS_NUM_THREADS"] = driver_threads
    with (directory / f"{name}.log").open("w") as log:
        try:
            proc = subprocess.run(
                argv,
                cwd=directory,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=None if timeout == 0 else timeout,
                env=environment,
            )
            code = proc.returncode
        except subprocess.TimeoutExpired:
            code = 124
    return {"returncode": code, "wall_s": time.monotonic() - start}


def tracking_arguments(args, config, spec, stage):
    """The tracking flags of a native stage: the board's file store under
    the campaign output, the board as the experiment, one run per stage
    of a cell, and the tracking server of the environment when set."""
    experiment = config.get("mlflow_experiment") or args.output.name
    flags = [
        "--mlflow-store", args.output / "mlruns",
        "--mlflow-experiment", experiment,
        "--mlflow-run-name", f"{spec['label']} {stage}",
        "--mlflow-tag", f"cell={spec['label']}",
        "--mlflow-tag", f"set={spec['set']}",
        "--mlflow-tag", f"board={args.output.name}",
        "--mlflow-tag", f"manifest={args.manifest.name}",
    ]
    if os.environ.get("SLURM_JOB_ID"):
        flags += ["--mlflow-tag", f"slurm_job={os.environ['SLURM_JOB_ID']}"]
    tracking_uri = os.environ.get("GPR_MLFLOW_TRACKING_URI")
    if tracking_uri:
        flags += ["--mlflow-tracking-uri", tracking_uri]
    return flags


def attach_cell_run(record):
    """The run the cell's verdict belongs to: the dimer's for a
    single-ended cell that reached it, the band's otherwise."""
    from mlflow_track import Run

    for stage in ("dimer", "band"):
        identity = (record.get(stage) or {}).get("mlflow")
        if identity:
            try:
                return Run.attach(identity)
            except (OSError, ValueError, KeyError) as error:
                print(f"[mlflow] cannot attach to the {stage} run: {error}", flush=True)
    return None


def record_verdict(record):
    """Log the stages the binaries do not see to the cell's run: the
    Hessian validation, the reference identity, the cost accounting, and
    the pass verdict, each under its own namespace so the record separates
    what the search measured from what the validation measured."""
    run = attach_cell_run(record)
    if run is None:
        return
    validation = record.get("validation") or {}
    run.log_metrics("validation.", {
        key: validation.get(key) for key in (
            "energy_eV", "max_force_eV_per_A", "force_l2_eV_per_A",
            "n_imaginary", "n_imaginary_above_frequency_tolerance",
            "n_soft_vibrational_modes", "n_unresolved_vibrational_modes",
            "is_first_order_saddle", "stencil_resolution_eV_per_A2_amu",
        )
    })
    if validation.get("imaginary_frequencies_cm_inv"):
        run.log_metric("validation.imaginary_frequency_cm_inv",
                       validation["imaginary_frequencies_cm_inv"][0])
    run.log_metrics("validation.", {
        "oracle_calls": record.get("validation_calls"),
        "wall_s": (record.get("validation_run") or {}).get("wall_s"),
    })
    identity = record.get("identity") or {}
    run.log_metrics("identity.", identity)
    run.log_metrics("cost.", {
        "search_calls": record.get("search_calls"),
        "search_wall_s": record.get("search_wall_s"),
        "validation_calls": record.get("validation_calls"),
        "reference_calls": record.get("reference_calls"),
        "total_oracle_calls": record.get("total_oracle_calls"),
        "pipeline_wall_s": record.get("pipeline_wall_s"),
    })
    for stage in ("band", "dimer"):
        entry = record.get(stage) or {}
        run.log_metrics(f"cost.{stage}.", {
            "calls": entry.get("calls"), "wall_s": entry.get("wall_s"),
            "returncode": entry.get("returncode"),
            "validation_wall_s": entry.get("validation_wall_s"),
        })
    run.log_metric("verdict.passed", bool(record.get("passed")))
    run.log_metric("verdict.converged", bool(record.get("converged")))
    run.set_tag("verdict.passed", "yes" if record.get("passed") else "no")
    run.set_tag("verdict.rule", str(record.get("acceptance_rule", "")))
    if record.get("error"):
        run.set_tag("verdict.error", record["error"][:500])
    for stage in ("band", "dimer"):
        other = (record.get(stage) or {}).get("mlflow")
        if other and other["run_id"] != run.run_id:
            run.set_tag(f"{stage}_run_id", other["run_id"])
    run.finish("FINISHED" if not record.get("error") else "FAILED")


def campaign_potential(config):
    """The oracle backend of the campaign: the UMA engine or a metatomic model."""
    potential = config.get("potential", "uma")
    if potential not in ("uma", "metatomic"):
        raise ValueError(f"unsupported campaign potential: {potential}")
    return potential


def oracle_device(config):
    """The device the oracle evaluates on; both drivers take it as --device."""
    device = config.get("oracle_device", "cpu")
    if device not in ("cpu", "cuda"):
        raise ValueError(f"oracle_device must be cpu or cuda, not {device!r}")
    return device


def oracle_calculator(config, spec, model, engine):
    """An ASE calculator on the campaign oracle that counts its calls."""
    if campaign_potential(config) == "uma":
        from rgpot_uma_calculator import UmaEngineCalculator

        return UmaEngineCalculator(
            model,
            engine,
            ROOT / "subprojects/rgpot/CppCore/rgpot/rpc/Potentials.capnp",
            charge=spec["charge"],
            spin=spec["spin"],
            task=spec["task"],
        )
    from metatomic.torch.ase_calculator import MetatomicCalculator

    class CountingMetatomicCalculator(MetatomicCalculator):
        oracle_calls = 0

        def calculate(self, atoms=None, properties=None, system_changes=None):
            self.oracle_calls += 1
            return super().calculate(atoms, properties, system_changes)

        def close(self):
            pass

    return CountingMetatomicCalculator(model=str(model), device="cpu")


def validate_native_saddle(args, spec, model, engine, saddle, record):
    from validate_saddle import analyze_saddle
    from oracle_stencil import OracleStencilCalculator

    invocation = {
        "entrypoint": "validate_saddle.analyze_saddle",
        "source_sha256": digest(ROOT / "scripts/validate_saddle.py"),
        "runner_sha256": digest(__file__),
        "geometry": str(saddle / "pos.con"),
        "model": str(model),
        "displacement": 0.01,
        "frequency_tolerance": 50.0,
        "timeout_s": stage_timeout(args),
    }
    measured = record.get("native_validation")
    if measured:
        invocation["stencil"] = measured["path"]
        invocation["stencil_sha256"] = digest(measured["path"])
        invocation["calculator_source_sha256"] = digest(
            ROOT / "scripts/oracle_stencil.py"
        )
    dump_json(saddle / "validation.invoke.json", invocation)
    validation = {"returncode": 1, **invocation}
    record["validation_run"] = validation
    calculator = None
    refinement_calculator = None
    refinement_start_calls = 0
    start = time.monotonic()

    def timeout_handler(signum, frame):
        raise TimeoutError("native saddle validation exceeded its deadline")

    previous_handler = signal.signal(signal.SIGALRM, timeout_handler)
    previous_timer = signal.setitimer(signal.ITIMER_REAL, stage_timeout(args))
    try:
        atoms = read(saddle / "pos.con")
        engine_start = time.monotonic()
        sys.path.insert(0, str(WORKFLOW / "analysis"))
        from audit_soft_saddle import measure_refinement, measure_stencil, retain_stencil
        from replay_observation_archive import load_library

        output = saddle / "validation"
        output.mkdir(exist_ok=True)
        build = getattr(args, "build", None)
        config = getattr(args, "campaign_config", {})
        library = build / "lib/libreadcon_db.so" if build is not None else None
        if not measured and library is None:
            raise ValueError("Live saddle validation requires a native build directory")
        if measured:
            calculator = OracleStencilCalculator(measured["path"])
            if calculator.displacement != invocation["displacement"]:
                raise ValueError(
                    "native stencil displacement differs from the validator"
                )
            if calculator.recorded_oracle_calls != measured["calls"]:
                raise ValueError(
                    "native stencil call count differs from the provider log"
                )
            if not np.any(atoms.cell.array):
                # An omitted input cell leaves the native oracle's vacuum box
                # authoritative; explicit cells still require an exact match.
                validation["input_cell_A"] = atoms.cell.array.tolist()
                atoms.set_cell(calculator.cell)
                validation["cell_source"] = "native_oracle_stencil"
            calculator.attach(atoms)
            validation["measurement_load_s"] = time.monotonic() - engine_start
            validation["native_measurement_wall_s"] = measured["wall_s"]
            if library is not None:
                retain_stencil(calculator, output, load_library(library))
        else:
            calculator = oracle_calculator(args.campaign_config, spec, model, engine)
            validation["engine_initialization_s"] = time.monotonic() - engine_start
            path, stencil = measure_stencil(
                atoms, calculator, invocation["displacement"], output,
                load_library(library))
            stored = OracleStencilCalculator(path)
            stored.attach(atoms)
            validation["stencil"] = str(path)
            validation["stencil_sha256"] = digest(path)
            validation["measurement_wall_s"] = stencil["wall_s"]
        if library is not None:
            validation["observation_archive"] = str(output / "obs-archive")
            validation["database_library_sha256"] = digest(library)
            validation["archive_roundtrip_verified"] = True
        def acquire_refinement(positions):
            nonlocal refinement_calculator, refinement_start_calls
            if refinement_calculator is None:
                refinement_calculator = (oracle_calculator(args.campaign_config, spec, model, engine)
                                         if measured else calculator)
                refinement_start_calls = refinement_calculator.oracle_calls
            gradients, retained = measure_refinement(
                atoms, refinement_calculator, positions, output, load_library(library))
            previous = validation.get("index_refinement", {})
            validation["index_refinement"] = {
                **retained,
                "oracle_calls": previous.get("oracle_calls", 0) + retained["oracle_calls"],
                "wall_s": previous.get("wall_s", 0.0) + retained["wall_s"],
            }
            return gradients

        analysis_start = time.monotonic()
        report = analyze_saddle(
            atoms,
            displacement=invocation["displacement"],
            frequency_tolerance=invocation["frequency_tolerance"],
            refinement_evaluator=acquire_refinement if library is not None else None,
        )
        refinement_calls = (refinement_calculator.oracle_calls - refinement_start_calls
                            if refinement_calculator is not None else 0)
        if library is not None:
            validation["observation_archive_sha256"] = digest(
                output / "obs-archive/observations.rdb/data.mdb")
        validation["analysis_wall_s"] = time.monotonic() - analysis_start
        validation_calls = measured["calls"] + refinement_calls if measured else calculator.oracle_calls
        analysis_calculator = calculator if measured else stored
        validation["measurements_used"] = analysis_calculator.measurements_used
        validation["additional_oracle_calls"] = analysis_calculator.oracle_calls + refinement_calls
        measurement_count = len(analysis_calculator.positions)
        expected_measurements = (
            analysis_calculator.recorded_oracle_calls
            + int(getattr(analysis_calculator, "center_reused", False))
        )
        if (
            expected_measurements != measurement_count
            or analysis_calculator.measurements_used != measurement_count
        ):
            raise ValueError(
                "saddle analysis did not consume the full oracle stencil"
            )
        report.update(
            geometry=invocation["geometry"],
            model=invocation["model"],
            potential_backend=campaign_potential(config),
            uma={
                "engine": str(engine),
                "charge": spec["charge"],
                "spin": spec["spin"],
                "task": spec["task"],
                "oracle_calls": validation_calls,
            },
        )
        dump_json(saddle / "validation.json", report)
        dump_json(saddle / "validation.log", report)
        validation["returncode"] = 0
        return report
    finally:
        signal.setitimer(signal.ITIMER_REAL, *previous_timer)
        signal.signal(signal.SIGALRM, previous_handler)
        validation["wall_s"] = (
            time.monotonic() - start + (measured["wall_s"] if measured else 0)
        )
        record["validation_calls"] = (
            measured["calls"] + (refinement_calculator.oracle_calls - refinement_start_calls
                                  if refinement_calculator is not None else 0)
            if measured
            else calculator.oracle_calls
            if calculator is not None
            else None
        )
        if refinement_calculator is not None and refinement_calculator is not calculator:
            refinement_calculator.close()
        if calculator is not None:
            calculator.close()


def record_native_stencil(record, stage, text, stencil_path):
    measurements = re.findall(
        r"^Cartesian validation stencil: calls=(\d+) wall_s=(\S+) complete=(\d+)$",
        text,
        re.M,
    )
    measured_calls = int(measurements[-1][0]) if measurements else None
    measured_wall = float(measurements[-1][1]) if measurements else 0.0
    if measurements and stencil_path.is_file():
        stencil_metadata = json.loads(stencil_path.read_text())
        measured_wall = float(stencil_metadata["wall_s"])
    record["native_validation"] = {
        "path": str(stencil_path),
        "calls": measured_calls,
        "wall_s": measured_wall,
    }
    record["validation_calls"] = measured_calls
    record[stage]["validation_wall_s"] = measured_wall


def record_search_cost(record):
    stages = [record[name] for name in ("band", "dimer") if name in record]
    calls = [stage.get("calls") for stage in stages]
    record["search_calls"] = (
        sum(calls) if all(value is not None for value in calls) else None
    )
    record["search_calls_lower_bound"] = any(
        stage.get("calls") is None or not stage.get("calls_complete", True)
        for stage in stages
    )
    record["search_wall_s"] = sum(
        stage.get("wall_s", 0) - stage.get("validation_wall_s", 0) for stage in stages
    )
    validation_calls = record.get(
        "validation_calls", None if "validation_run" in record else 0
    )
    preparation = record.get("seed_preparation", {})
    preparation_calls = preparation.get("calls", None if preparation else 0)
    record["seed_preparation_calls"] = preparation_calls
    record["search_calls_with_seed_preparation"] = (
        record["search_calls"] + preparation_calls
        if record["search_calls"] is not None and preparation_calls is not None else None
    )
    total_parts = [*calls, preparation_calls, validation_calls, record.get("reference_calls", 0)]
    record["total_oracle_calls"] = (
        sum(total_parts) if all(value is not None for value in total_parts) else None
    )
    record["total_oracle_calls_lower_bound"] = record[
        "search_calls_lower_bound"
    ] or any(value is None for value in total_parts) or not preparation.get("calls_complete", True)


def h5_values(path, dataset):
    proc = subprocess.run(
        ["h5dump", "-d", dataset, "-m", "%.17g", "-y", "-w", "0", str(path)],
        capture_output=True,
        text=True,
        check=True,
    )
    match = re.search(r"DATA \{(.*?)\}", proc.stdout, re.S)
    if not match:
        raise ValueError(f"missing data in {dataset}")
    return np.array([float(x) for x in match[1].split(",") if x.strip()])


CON_POSITIONS = Path(__file__).resolve().parent / "con_positions.py"


def write_positions(template, positions, destination):
    """Preserve CON species order and fixed-atom flags for orientation rows."""
    rows = np.asarray(positions, dtype=float).reshape(-1, 3).tolist()
    proc = subprocess.run(
        [sys.executable, str(CON_POSITIONS), str(template), str(destination)],
        input=json.dumps(rows),
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise ValueError(proc.stderr.strip().splitlines()[-1] if proc.stderr.strip()
                         else f"con_positions.py failed with exit {proc.returncode}")


def _read_con_frames(con_path):
    """Parse CON frames, skipping optional Forces/Velocities sections."""
    lines = Path(con_path).read_text(encoding="utf-8").splitlines()
    positions_list = []
    energies_list = []
    i = 0
    n = len(lines)
    while i < n and any(l.strip() for l in lines[i:]):
        if i + 9 > n:
            raise ValueError(f"truncated CON frame header at line {i} in {con_path}")
        meta_line = lines[i + 1].strip()
        energy = None
        if meta_line.startswith("{"):
            try:
                meta = json.loads(meta_line)
                if "energy" in meta and meta["energy"] is not None:
                    energy = float(meta["energy"])
            except json.JSONDecodeError:
                pass
        n_types = int(lines[i + 6].split()[0])
        counts = [int(tok) for tok in lines[i + 7].split()[:n_types]]
        if len(counts) != n_types:
            raise ValueError(f"malformed component counts at line {i + 7} in {con_path}")
        i += 9
        coords = []
        for count in counts:
            if i + 2 + count > n:
                raise ValueError(f"truncated coordinate block at line {i} in {con_path}")
            i += 2
            for _ in range(count):
                parts = lines[i].split()
                coords.extend((float(parts[0]), float(parts[1]), float(parts[2])))
                i += 1
        while i < n:
            j = i
            while j < n and not lines[j].strip():
                j += 1
            if (
                j + 1 < n
                and " of Component " in lines[j + 1]
                and not lines[j + 1].lstrip().startswith("Coordinates ")
            ):
                i = j
                for count in counts:
                    i += 2 + count
            else:
                break
        positions_list.append(np.asarray(coords, dtype=float))
        energies_list.append(energy)
    return positions_list, energies_list


def _read_band_con(con_path):
    """``_read_con_frames`` for a band, which has at least two frames."""
    positions_list, energies_list = _read_con_frames(con_path)
    if len(positions_list) < 2:
        raise ValueError(f"CON band at {con_path} has fewer than two frames")
    return positions_list, energies_list


def _band_h5_layout(h5_path):
    if not Path(h5_path).is_file():
        return "con"
    top = subprocess.run(
        ["h5ls", str(h5_path)],
        capture_output=True, text=True, check=True,
    ).stdout.split()
    if "path" in top:
        return "path"
    if "converged" in top:
        return "converged"
    return "trace"


def band_endpoint_floor(band):
    h5_path = band / "band.h5"
    layout = _band_h5_layout(h5_path)
    if layout == "path":
        all_energies = h5_values(h5_path, "/path/energies")
        if len(all_energies) < 2:
            raise ValueError("band has fewer than two converged images")
        energies = [float(all_energies[0]), float(all_energies[-1])]
    elif layout == "converged":
        groups = subprocess.run(
            ["h5ls", f"{h5_path}/converged"],
            capture_output=True, text=True, check=True,
        ).stdout.split()
        images = sorted(int(name) for name in groups if name.isdigit())
        if len(images) < 2:
            raise ValueError("band has fewer than two converged images")
        energies = [h5_values(h5_path, f"/converged/{i}/energy")[0]
                    for i in (images[0], images[-1])]
    else:
        _, con_energies = _read_band_con(band / "band.con")
        if con_energies[0] is not None and con_energies[-1] is not None:
            energies = [float(con_energies[0]), float(con_energies[-1])]
        else:
            trace_groups = subprocess.run(
                ["h5ls", f"{h5_path}/trace"],
                capture_output=True, text=True, check=True,
            ).stdout.split()
            steps = sorted(int(name) for name in trace_groups if name.isdigit())
            if not steps:
                raise ValueError(f"band.h5 at {h5_path} has neither /path, /converged, nor trace steps")
            all_energies = h5_values(h5_path, f"/trace/{steps[-1]}/energies")
            energies = [float(all_energies[0]), float(all_energies[-1])]
    if not all(np.isfinite(energies)):
        raise ValueError("band endpoint energies are nonfinite")
    return float(max(energies))


def band_peak(band, template, destination):
    text = (band / "gprn.log").read_text()
    hits = re.findall(r"Max-energy image index:\s*(\d+)", text)
    if not hits or int(hits[-1]) == 0:
        raise ValueError("band does not report an interior maximum")
    peak = int(hits[-1])
    h5_path = band / "band.h5"
    layout = _band_h5_layout(h5_path)
    if layout == "path":
        n_images = len(h5_values(h5_path, "/path/energies"))
        images = h5_values(h5_path, "/path/images").reshape(n_images, -1)
        position = images[peak]
        left = images[peak - 1]
        right = images[peak + 1]
    elif layout == "converged":
        position = h5_values(h5_path, f"/converged/{peak}/positions")
        left = h5_values(h5_path, f"/converged/{peak - 1}/positions")
        right = h5_values(h5_path, f"/converged/{peak + 1}/positions")
    else:
        positions, _ = _read_band_con(band / "band.con")
        position = positions[peak]
        left = positions[peak - 1]
        right = positions[peak + 1]
    if not np.isfinite(position).all():
        raise ValueError("band peak positions are nonfinite")
    tangent = right - left
    norm = np.linalg.norm(tangent)
    if not np.isfinite(norm) or norm == 0:
        raise ValueError("band peak has no finite tangent")
    write_positions(template, position.reshape(-1, 3), destination / "pos.con")
    np.savetxt(
        destination / "direction.dat", (tangent / norm).reshape(-1, 3), fmt="%.17g"
    )
    return peak


def dimer_calls_complete(text, *, require_total=False, returncode=0):
    if re.search(r"^Oracle calls \(dimer total\):\s*\d+\s*$", text, re.M):
        return True
    # A force-converged phase can be refused by the external stencil and
    # followed by another search. Only the driver total closes that count.
    if require_total or returncode not in (0, 2):
        return False
    return bool(re.search(
        r"Final convergence obtained[^\n]*(?:"
        r"total number of image evaluations:\s*\d+|\(\d+ image evaluations\))",
        text,
    ))


def partial_ocineb_calls(text):
    """Lower bound from disjoint band attempts and measured dimer bursts."""
    restarts = refinements = band = bursts = active_burst = 0
    observed = False
    for line in text.splitlines():
        if line.startswith("[gprn] restart "):
            restarts += refinements + band
            refinements = band = 0
        elif match := re.search(r"^\[ocineb\] attempt \d+.*\bcalls=(\d+)", line):
            # Refinement summaries include the preceding coarse bands.
            refinements = max(refinements + band, int(match[1]))
            band = 0
            observed = True
        elif match := re.search(r"^\[ocineb\] burst:.*\boracle\+=(\d+)", line):
            # The completed burst count subsumes its progress checkpoints.
            bursts += int(match[1])
            active_burst = 0
            observed = True
        elif match := re.search(
            r"^\[(?:gp_)?(?:oie|aie)\].*\boracle_calls=(\d+)", line
        ):
            band = max(band, int(match[1]))
            observed = True
        elif line.startswith(("Outer relaxation iteration:", "[dimer-oracle]")):
            if match := re.search(r"\boracle_calls=(\d+)", line):
                active_burst = max(active_burst, int(match[1]))
                observed = True
        elif match := re.search(
            r"total number of image evaluations:\s*(\d+)|\((\d+) image evaluations\)",
            line,
        ):
            active_burst = max(active_burst, int(match[1] or match[2]))
            observed = True
    return restarts + refinements + band + bursts + active_burst if observed else None


def oracle_calls(text, program="gprn"):
    terminal = (r"Oracle calls \(dimer total\):\s*(\d+)"
                if program == "gprd" else
                r"Oracle calls \(to convergence\):\s*(\d+)")
    hits = re.findall(terminal, text)
    if hits:
        return int(hits[-1])
    partial = [int(value) for value in re.findall(r"oracle_calls=(\d+)", text)]
    if program == "gprn":
        counted = partial_ocineb_calls(text)
        if counted is not None:
            partial.append(counted)
    if program == "gprd":
        hits = re.findall(
            r"total number of image evaluations:\s*(\d+)|\((\d+) image evaluations\)",
            text,
        )
        partial.extend(int(next(value for value in hit if value)) for hit in hits)
    return max(partial) if partial else None


def finishes_with_dimer(config, spec):
    """Select the final solver from the protocol, independently of the molecule."""
    if "final_stage" in config:
        method = config["final_stage"]
        if method not in ("gprn", "gprd"):
            raise ValueError("final_stage must name gprn or gprd")
        if "birkholz_method" in config:
            raise ValueError("a shared final_stage cannot carry a Birkholz override")
        if method == "gprn" and spec.get("dimer_seed"):
            raise ValueError("a supplied dimer seed requires gprd")
        return method == "gprd"
    # Panel-specific comparison manifests have no shared final stage.
    method = config.get("birkholz_method", "gprd")
    if method not in ("gprd", "ocineb"):
        raise ValueError("unknown Birkholz search method")
    if spec["set"] != "birkholz":
        return False
    if method == "ocineb" and (not config.get("band_use_mmf", False) or spec.get("dimer_seed")):
        raise ValueError("OCINEB requires its native band and minimum-mode handoff")
    return method == "gprd"


def run_native_band(args, config, spec, cell, record, common, runtime_manifest,
                    reactant, product, band, saddle, single_ended):
    use_mmf = config.get(
        "band_use_mmf", config.get("baker_use_mmf", False) and not single_ended
    )
    if not isinstance(use_mmf, bool):
        raise ValueError("band_use_mmf must be boolean")
    threshold = (
        config["band_stage_force"] if single_ended else config["force_tolerance"]
    )
    maxiter = (
        config["band_stage_max_iterations"]
        if single_ended
        else config["band_max_iterations"]
    )
    seed_iterations = config.get("band_seed_iterations")
    if seed_iterations is not None:
        if (not single_ended or type(seed_iterations) is not int
                or seed_iterations < 1):
            raise ValueError("band_seed_iterations requires a positive single-ended budget")
        maxiter = seed_iterations
    # A specified seed iteration budget hands the measured band to GPRD.
    # Wall-budget restarts would repeat that budget instead of handing off.
    band_wall_seconds = 0 if seed_iterations is not None else stage_timeout(args)
    command = [
        args.build / "gprn",
        "--reactant",
        reactant,
        "--product",
        product,
        "--nebmode",
        config["band_mode"],
        "--use-mmf",
        str(use_mmf).lower(),
        "--nimages",
        config["band_images"],
        "--converged-force",
        threshold,
        "--max-iterations",
        maxiter,
        # The stage budget: a band that ends early unconverged, or converged
        # onto a climbing image its index certificate refuted, restarts on
        # its retained session while the budget lasts.
        "--max-wall-seconds",
        str(band_wall_seconds),
        "--climbing-image-converged-only",
        str(config.get("climbing_image_converged_only", True)).lower(),
        "--climbing-image",
        "true",
        # When the band seeds GPRD, check the final saddle in the dimer stage.
        "--ci-index-certificate",
        str(config.get("ci_index_certificate", not single_ended)).lower(),
        "--band-refinements",
        config.get("band_refinements", 0),
        "--band-certificate-force-scale",
        config.get("band_certificate_force_scale", 1.0),
        "--idpp",
        "true",
        "--sidpp",
        "true",
        "--sidpp-geodesic",
        str(config["sidpp_geodesic"]).lower(),
        "--gp-manifold-chart",
        str(config.get("gp_manifold_chart", False)).lower(),
        *common,
        "--gp-model-profile",
        "gprd_zbl",
        "--gp-zbl-prior-mean",
        "true",
        "--gp-learn-noise",
        str(config["learn_noise"]).lower(),
        "--seed-full-chain",
        "true",
        "--geometric-spring",
        "false",
        "--spring-constant",
        config["spring_constant"],
        "--ls-prior",
        "true",
        *uncertainty_stage_args(config, "band"),
        "--hyperparameter-mode",
        config["hyperparameter_mode"],
        *anneal_stage_args(config),
        "--neb-band-engine",
        config["band_engine"],
        "--gp-adaptive-prune",
        "true",
        "--gp-adaptive-prune-max",
        config["band_max_observations"],
        "--gp-hssvd",
        str(config.get("band_hssvd", True)).lower(),
        "--linalg-threads",
        config.get("linalg_threads", 1),
        "--seed",
        config["seed"],
        "--gp-observation-archive",
        "auto",
        "--output",
        band / "band.h5",
        "--full-h5",
        "true",
        "--write-con",
        band / "band.con",
    ]
    command.extend(tracking_arguments(args, config, spec, "band"))
    if "gp_robust_nu" in config:
        command.extend(["--gp-robust-nu", str(config["gp_robust_nu"])])
    if "trust_ratio_at_limit" in config:
        command.extend(["--trust-ratio-at-limit", str(config["trust_ratio_at_limit"])])
    if "gp_fit_step_stop" in config:
        command.extend(["--gp-fit-step-stop", str(config["gp_fit_step_stop"]).lower()])
    for name in ("gp_drift_budget", "kernel_support_freezes_band", "rho_trust"):
        if name in config:
            command.extend(["--" + name.replace("_", "-"), str(config[name]).lower()])
    if "band_midpoint_certificate" in config:
        command.extend(["--band-midpoint-certificate",
                        str(config["band_midpoint_certificate"]).lower()])
    for name in ("dimer_use_global_gp", "gp_local_tier"):
        if name in config:
            if not isinstance(config[name], bool):
                raise ValueError(f"{name} must be boolean")
            command.extend(["--" + name.replace("_", "-"), str(config[name]).lower()])
    if use_mmf and "dimer_analytic_curvature" in config:
        analytic = config["dimer_analytic_curvature"]
        if not isinstance(analytic, bool):
            raise ValueError("dimer_analytic_curvature must be boolean")
        if not runtime_manifest.get("capabilities", {}).get("gprn", {}).get("analytic_curvature", False):
            raise ValueError("gprn runtime lacks independent analytic curvature selection")
        command.extend(["--dimer-analytic-curvature", str(analytic).lower()])
    if "mmf_handoff_policy" in config:
        command.extend(["--mmf-handoff-policy", config["mmf_handoff_policy"]])
    if "gp_report_level" in config:
        command.extend(["--gp-report-level", config["gp_report_level"]])
    for name in ("gp_geodesic_prior", "gp_geodesic_image_prior"):
        if name in config:
            if not runtime_manifest.get("capabilities", {}).get("gprn", {}).get(name, False):
                raise ValueError(f"gprn runtime does not support {name}")
            command.extend(["--" + name.replace("_", "-"), str(config[name]).lower()])
    use_stencil = not single_ended and runtime_manifest.get("capabilities", {}).get(
        "gprn", {}
    ).get("oracle_stencil", False)
    stencil_path = saddle / "oracle-stencil.json"
    if use_stencil:
        command.extend(
            ["--oracle-stencil", stencil_path, "--oracle-stencil-step", 0.01]
        )
    command.extend(config.get("band_extra_args", []))
    saved_band = record.get("band", {})
    seed_checkpoint = (
        single_ended
        and saved_band.get("returncode") in (0, 2)
        and (band / "band.h5").is_file()
        and (band / "gprn.log").is_file()
        and "Path written to:" in (band / "gprn.log").read_text()
    )
    if not (args.resume and (saved_band.get("peak") is not None or seed_checkpoint)):
        record["band"] = execute(
            native_command(args, command), band, "gprn", stage_timeout(args)
        )
        band_text = (band / "gprn.log").read_text()
        if use_stencil:
            record_native_stencil(record, "band", band_text, stencil_path)
        record["band"]["mlflow"] = read_identity(band / "mlflow.run.json")
        record["band"]["calls"] = oracle_calls(band_text)
        record["band"]["calls_complete"] = "Oracle calls (to convergence):" in band_text
        record["band"]["binary_sha256"] = digest(args.build / "gprn")
        record["band"]["runtime_sha256"] = digest(args.build / "runtime.json")
        convergence = re.findall(r"^Converged:\s*(yes|no)", band_text, re.M)
        record["band"]["converged"] = bool(convergence and convergence[-1] == "yes")
        certificate = re.findall(
            r"^Climbing-image index certificate: (.*?) calls=(\d+)$",
            band_text,
            re.M,
        )
        record["band"]["index_certificate"] = (
            {"report": certificate[-1][0], "calls": int(certificate[-1][1])}
            if certificate
            else None
        )
        record["band"]["index_escape_dimer_used"] = (
            "[ocineb] index escape seed:" in band_text
            or "[ocineb] index escape (gprd):" in band_text
        )
        record["band"]["off_path_dimer_used"] = "(dimer-refined)" in band_text
        record["band"]["use_mmf"] = use_mmf
        record["method"] = (
            "gprd"
            if single_ended
            else config["band_mode"].replace("_", "-")
            + ("-ocineb" if (use_mmf
                             or record["band"]["index_escape_dimer_used"]
                             or record["band"]["off_path_dimer_used"])
               else "-cineb")
        )
        dump_json(cell / "result.json", record)
        allowed_codes = (0, 2) if single_ended else (0,)
        if record["band"]["returncode"] not in allowed_codes:
            raise RuntimeError(
                f"native band failed with exit {record['band']['returncode']}; see {band / 'gprn.log'}"
            )
        record["band"]["peak"] = band_peak(band, reactant, saddle)
        dump_json(cell / "result.json", record)
    else:
        record["reused_band"] = True
        record["band"]["peak"] = band_peak(band, reactant, saddle)
        dump_json(cell / "result.json", record)
    return record["band"]["converged"] and record["band"]["returncode"] == 0


def run_case(args, config, spec, cell, record):
    from native_inputs import validate_native_inputs

    validate_native_inputs(args.data, [spec])
    args.campaign_config = config
    potential = campaign_potential(config)

    engine = args.build / "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so"
    if potential == "uma" and not engine.is_file():
        raise FileNotFoundError(
            f"build the native validation engine before running: {engine}"
        )

    model = args.data / spec["model"]
    if digest(model) != spec["sha256"]:
        raise ValueError("model checksum differs from the campaign manifest")
    # The independent validation evaluates on the CPU in its own process. A
    # cell whose search uses a package traced for another device names the
    # CPU package of the same model for it.
    validation_model = model
    if "validation_model" in spec:
        validation_model = args.data / spec["validation_model"]
        if digest(validation_model) != spec["validation_sha256"]:
            raise ValueError(
                "validation model checksum differs from the campaign manifest")
    endpoint = args.data / spec["endpoints"]
    reactant, product = endpoint / "reactant.con", endpoint / "product.con"
    record["inputs"] = {str(path): digest(path) for path in (model, reactant, product)}
    record["binaries"] = {name: digest(args.build / name) for name in ("gprn", "gprd")}
    runtime = args.build / "runtime.json"
    if not runtime.is_file():
        raise FileNotFoundError(f"freeze the native runtime before running: {runtime}")
    runtime_manifest = json.loads(runtime.read_text())
    verify_runtime_hashes(args.build, runtime_manifest["files"])
    record["runtime"] = runtime_manifest
    validate_native_environment_model(runtime_manifest, config)
    from native_inputs import environment_gpu_arguments, training_product_arguments
    gpu_kernel = environment_gpu_arguments(runtime_manifest, config, args.build)
    training_kernel = training_product_arguments(runtime_manifest, config, args.build)
    if os.environ.get("GPR_GPU_PREFIX") or gpu_kernel or training_kernel or os.environ.get("GPR_KERNEL_FLOAT_LIB"):
        accelerator = subprocess.check_output(
            [sys.executable, str(WORKFLOW / "scripts/capture_native_gpu.py")], text=True
        )
        record["accelerator"] = json.loads(accelerator)
    dump_json(cell / "result.json", record)
    common = [
        "--gp-active-posterior",
        str(config.get("active_posterior", False)).lower(),
        "--gp-environment-residuals",
        str(config.get("environment_residuals", False)).lower(),
    ]
    # The hyperparameter objective's stationarity test before every refit
    # (secant curvature model): a stationary optimum holds theta, a moved
    # one takes its Newton step, the optimizer runs only when neither
    # applies. Both drivers accept it.
    if "theta_shift_skip_auto" in config:
        common += ["--theta-shift-skip-auto",
                   str(config["theta_shift_skip_auto"]).lower()]
    # Newer drivers only: the constant the GP reverts to off its data and the
    # additive two-body correction candidate of the active refit.
    if "prior_mean_statistic" in config:
        common += ["--gp-prior-mean-statistic", str(config["prior_mean_statistic"])]
    if "additive_pair_residuals" in config:
        common += [
            "--gp-additive-pair-residuals",
            str(config["additive_pair_residuals"]).lower(),
        ]
    common += [
        "--gp-pair-cutoff",
        str(config.get("pair_cutoff", 0.0)),
        "--gp-pair-cutoff-width",
        str(config.get("pair_cutoff_width", 0.0)),
        "--potential",
        potential,
        "--model",
        model,
    ]
    if potential == "uma":
        common += [
            "--task-name",
            spec["task"],
            "--uma-charge",
            spec["charge"],
            "--uma-spin",
            spec["spin"],
        ]
    # A metatomic model is charge- and spin-agnostic; the campaign census
    # stays in the record for the reference, not for the oracle. Either
    # oracle evaluates on the manifest's device (cpu unless set); on cuda the
    # ranks of the step share the one GPU the cell job allocates.
    common += ["--device", oracle_device(config)]
    common.extend(gpu_kernel)
    if config.get("gp_nonperiodic", False):
        for program in ("gprn", "gprd"):
            if not runtime_manifest.get("capabilities", {}).get(program, {}).get("nonperiodic_gp", False):
                raise ValueError(f"{program} runtime cannot select a nonperiodic GP")
        common.extend(["--gp-nonperiodic", "true"])
    kappa_beta = float(config.get("dimer_kappa_beta", 0.0))
    if not np.isfinite(kappa_beta) or kappa_beta < 0:
        raise ValueError("dimer_kappa_beta must be finite and nonnegative")
    if kappa_beta > 0:
        capabilities = runtime_manifest["capabilities"]
        if not all(capabilities[name].get("kappa_dimer", False) for name in ("gprn", "gprd")):
            raise ValueError("native executables lack kappa dimer selection")
        if not capabilities.get("rgsaddle", {}).get("kappa_dimer", False):
            raise ValueError("native rgsaddle lacks the kappa force ABI")
        common.extend(["--dimer-kappa-beta", str(kappa_beta)])
    record["dimer_kappa_beta"] = kappa_beta
    if config.get("pair_environment_types", True) and spec.get("environment_types"):
        environment_types = args.data / spec["environment_types"]
        record["inputs"][str(environment_types)] = digest(environment_types)
        common.extend(["--gp-environment-types", environment_types])
    band = cell / "band"
    band.mkdir(exist_ok=True)
    single_ended = finishes_with_dimer(config, spec)
    saddle = cell / "saddle"
    saddle.mkdir(exist_ok=True)
    if single_ended:
        from prepare_petmad_assets import populate_message_from_toml
        import capnp

        with args.params.open("rb") as stream:
            parameters = tomllib.load(stream)
        parameters["cellDimensions"] = read(reactant).cell.array.reshape(-1).tolist()
        parameters["problem"]["finalConvergenceForce"] = config["force_tolerance"]
        parameters["problem"]["convergenceForceNorm"] = {
            "max_force_on_atom": "maxForceOnAtom", "l2": "l2Norm"
        }[config.get("force_norm", "l2")]
        schema = ROOT / "schema/gprd_params.capnp"
        message = populate_message_from_toml(parameters, capnp.load(str(schema)))
        with (saddle / "params.bin").open("wb") as stream:
            message.write(stream)
        record["inputs"][str(args.params)] = digest(args.params)
        record["inputs"][str(schema)] = digest(schema)
        record["inputs"][str(saddle / "params.bin")] = digest(saddle / "params.bin")
    dump_json(cell / "result.json", record)
    supplied_seed = bool(spec.get("dimer_seed"))
    if supplied_seed:
        from native_inputs import prepare_dimer_seed
        record["seed_preparation"] = prepare_dimer_seed(args.data, spec, saddle, reactant)
        seed = args.data / spec["dimer_seed"]["directory"]
        record["inputs"].update({str(seed / name): value for name, value in
                                 record["seed_preparation"]["files_sha256"].items()})
        record["method"] = "gprd"
        converged = False
        dump_json(cell / "result.json", record)
    else:
        converged = run_native_band(
            args, config, spec, cell, record,
            common + training_product_arguments(runtime_manifest, config, args.build, "band"),
            runtime_manifest,
            reactant, product, band, saddle, single_ended)
    if single_ended:
        command = [
            args.build / "gprd",
            "--pos",
            saddle / "pos.con",
            "--orient",
            saddle / "direction.dat",
            "--config",
            saddle / "params.bin",
            *common,
            *training_product_arguments(runtime_manifest, config, args.build, "dimer"),
            *uncertainty_stage_args(config, "dimer"),
            "--hyperparameter-mode",
            config.get("dimer_hyperparameter_mode", config["hyperparameter_mode"]),
            *anneal_stage_args(config, "dimer_"),
            "--gp-model-profile",
            "gprd_zbl",
            "--gp-zbl-prior-mean",
            "true",
            "--gp-hssvd",
            str(config.get("dimer_hssvd", True)).lower(),
            "--gp-no-output-norm",
            str(config.get("dimer_no_output_norm", True)).lower(),
            "--linalg-threads",
            config.get("linalg_threads", 1),
            "--gp-observation-archive",
            "auto",
        ]
        if "dimer_project_rotations" in config:
            command.extend([
                "--dimer-project-rotations",
                str(config["dimer_project_rotations"]).lower(),
            ])
        if "dimer_analytic_curvature" in config:
            command.extend([
                "--dimer-hssvd-analytic-curvature",
                str(config["dimer_analytic_curvature"]).lower(),
            ])
        if "dimer_index_recovery" in config:
            command.extend([
                "--dimer-index-recovery",
                str(config["dimer_index_recovery"]).lower(),
            ])
        if config.get("dimer_ls_prior", False):
            command.extend(["--ls-prior", "true"])
        if runtime_manifest.get("capabilities", {}).get("gprd", {}).get(
            "dimer_energy_floor", False
        ):
            # No first-order saddle between the band endpoints lies below the
            # higher of their measured energies.
            command.extend(["--dimer-energy-floor", repr(band_endpoint_floor(band))])
        from native_inputs import dimer_seed_arguments
        command.extend(dimer_seed_arguments(spec, config, band))
        command.extend(tracking_arguments(args, config, spec, "dimer"))
        if "gp_robust_nu" in config:
            command.extend(["--gp-robust-nu", str(config["gp_robust_nu"])])
        if "gp_report_level" in config:
            command.extend(["--report-level", config["gp_report_level"]])
        use_stencil = runtime_manifest.get("capabilities", {}).get(
            "gprd", {}
        ).get("oracle_stencil", False)
        stencil_path = saddle / "oracle-stencil.json"
        if use_stencil:
            command.extend(["--oracle-stencil", stencil_path,
                            "--oracle-stencil-step", 0.01])
        command.extend(config.get("dimer_extra_args", []))
        record["dimer"] = execute(
            native_command(args, command), saddle, "gprd", stage_timeout(args)
        )
        record["dimer"]["binary_sha256"] = digest(args.build / "gprd")
        record["dimer"]["runtime_sha256"] = digest(runtime)
        text = (saddle / "gprd.log").read_text()
        if use_stencil:
            record_native_stencil(record, "dimer", text, stencil_path)
        record["dimer"]["mlflow"] = read_identity(saddle / "mlflow.run.json")
        record["dimer"]["calls"] = oracle_calls(text, "gprd")
        matches = re.findall(r"Converged:\s*(yes|no)", text, re.I)
        converged = bool(
            matches
            and matches[-1].lower() == "yes"
            and record["dimer"]["returncode"] == 0
        )
        record["dimer"]["converged"] = converged
        record["dimer"]["calls_complete"] = dimer_calls_complete(
            text, require_total=use_stencil, returncode=record["dimer"]["returncode"]
        )
        if record["dimer"]["returncode"] not in (0, 2):
            raise RuntimeError(
                f"native dimer failed with exit {record['dimer']['returncode']}; "
                f"see {saddle / 'gprd.log'}"
            )
        match = re.search(
            r"Final midpoint coordinates \(\d+ atoms\):\s*\n(.*?)End of final midpoint coordinates",
            text,
            re.S,
        )
        if not match:
            raise ValueError("dimer does not report final coordinates")
        coordinates = np.array(
            [[float(v) for v in line.split()] for line in match[1].strip().splitlines()]
        )
        write_positions(reactant, coordinates, saddle / "pos.con")
    record["converged"] = converged
    record_search_cost(record)
    dump_json(cell / "result.json", record)
    reuse_validation = (
        args.resume
        and record.get("reused_band")
        and not single_ended
        and record.get("validation")
        and record.get("validation_calls") is not None
    )
    if not reuse_validation:
        record["validation"] = validate_native_saddle(
            args, spec, validation_model, engine, saddle, record
        )
        dump_json(cell / "result.json", record)
    report = record["validation"]
    reference = args.data / spec["reference"]
    record["inputs"][str(reference)] = digest(reference)
    atoms = read(reference)
    # Every oracle evaluated in this process is on the CPU.
    calculator = oracle_calculator(config, spec, validation_model, engine)
    atoms.calc = calculator
    try:
        reference_energy = float(atoms.get_potential_energy())
    finally:
        record["reference_calls"] = calculator.oracle_calls
        calculator.close()
    record_search_cost(record)
    if "band" in record and not record.get("reused_band"):
        try:
            record["driver_costs"] = reconcile_evaluations(cell, record)
        except (KeyError, OSError, ValueError) as error:
            # An older runtime may have no diagnostic ledger. Never infer
            # zero post-search cost from an absent or incomplete report.
            record["driver_cost_error"] = str(error)
    delta = report["energy_eV"] - reference_energy
    record["identity"] = {
        "reference_energy_eV": reference_energy,
        "delta_eV": delta,
        "tolerance_eV": config["identity_energy_tolerance"],
    }
    record["acceptance_rule"] = ACCEPTANCE_RULES[
        config.get("reference_energy_rule", "diagnostic")]
    record["passed"] = native_saddle_accepted(record)



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=REPRO / "umaRuns/config/native_baker_birkholz.json",
    )
    parser.add_argument("--index", type=int, required=True)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument(
        "--params", type=Path, default=REPRO / "umaRuns/params/birkholz_dimer.toml"
    )
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--timeout", type=int, default=14400,
                        help="per-stage wall limit in seconds; 0 disables it")
    parser.add_argument("--case-timeout", type=int, default=0,
                        help="shared case wall limit in seconds; 0 disables it")
    parser.add_argument("--mpi-ranks", type=int)
    parser.add_argument("--exclusive-step", action="store_true",
                        help="ask Slurm for disjoint CPUs for this MPI step")
    parser.add_argument("--mpi-cpu-list", help="comma-separated logical core IDs for Open MPI 5")
    args = parser.parse_args()
    if args.timeout < 0 or args.case_timeout < 0:
        parser.error("--timeout and --case-timeout must be nonnegative")
    if args.mpi_ranks is not None:
        if args.mpi_ranks < 1:
            parser.error("--mpi-ranks must be positive")
        allocated = os.environ.get("SLURM_NTASKS")
        if allocated is not None and args.mpi_ranks > int(allocated):
            parser.error("--mpi-ranks exceeds the Slurm task allocation")
    for name in ("manifest", "data", "build", "params", "output"):
        setattr(args, name, getattr(args, name).resolve())
    config = json.loads(args.manifest.read_text())
    kernel_threads = config.get("kernel_threads", 1)
    linalg_threads = config.get("linalg_threads", 1)
    if any(not isinstance(value, int) or isinstance(value, bool) or value < 1
           for value in (kernel_threads, linalg_threads)):
        parser.error("kernel_threads and linalg_threads must be positive integers")
    if kernel_threads > 1 and linalg_threads > 1:
        parser.error("parallel kernel blocks require linalg_threads=1")
    args.threads_per_rank = max(kernel_threads, linalg_threads)
    args.kernel_execution_settings = config
    allocated_threads = os.environ.get("SLURM_CPUS_PER_TASK")
    if allocated_threads is not None and args.threads_per_rank > int(allocated_threads):
        parser.error("thread count exceeds the Slurm CPU allocation per rank")
    spec = config["cells"][args.index]
    cell = args.output / spec["set"] / spec["label"]
    cell.mkdir(parents=True, exist_ok=args.resume)
    record = {
        "case": spec,
        "settings": {k: v for k, v in config.items() if k != "cells"},
        "passed": False,
        "execution": {
            "mpi_ranks": args.mpi_ranks,
            "oracle_device": oracle_device(config),
            "mpi_cpu_list": args.mpi_cpu_list,
            "threads_per_rank": args.threads_per_rank,
            "accelerator": "gpu" if (os.environ.get("GPR_GPU_PREFIX")
                                     or os.environ.get("GPR_KERNEL_FLOAT_LIB")
                                     or os.environ.get("GPR_TRAINING_PRODUCT_LIB")
                                     or config.get("training_product_gpu", False)
                                     or config.get("dimer_training_product_gpu", False)
                                     or config.get("environment_gpu", False)) else "cpu",
            "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES"),
        },
    }
    if args.exclusive_step:
        record["execution"]["exclusive_step"] = True
    if args.case_timeout:
        record["execution"]["case_timeout_s"] = args.case_timeout
        record["execution"]["stage_timeout_s"] = args.timeout
    completed_pipeline_wall = 0.0
    if args.resume and (cell / "result.json").exists():
        saved = json.loads((cell / "result.json").read_text())
        if saved["case"] != record["case"] or saved["settings"] != record["settings"]:
            raise ValueError("resuming requires the same campaign inputs and settings")
        prepare_resume_execution(saved, record["execution"])
        for name, checksum in saved.get("inputs", {}).items():
            if "/saddle/" not in name and digest(Path(name)) != checksum:
                raise ValueError(f"resume input changed: {name}")
        record = saved
        completed_pipeline_wall = saved.get("pipeline_wall_s") or 0.0
        if record.get("passed"):
            print(json.dumps({"label": spec["label"], "passed": True, "reused": True}))
            return 0
        record.pop("error", None)
    record.pop("driver_costs", None)
    record.pop("driver_cost_error", None)
    record["status"] = "running"
    record["reused_band"] = False
    pipeline_start = time.monotonic()
    args.case_deadline = (pipeline_start + args.case_timeout
                          if args.case_timeout else None)
    try:
        run_case(args, config, spec, cell, record)
    except Exception as exc:
        record["error"] = f"{type(exc).__name__}: {exc}"
    finally:
        record_search_cost(record)
        record["pipeline_wall_s"] = time.monotonic() - pipeline_start
        if record.get("reused_band"):
            record["pipeline_wall_s"] += completed_pipeline_wall
        record["status"] = "finished"
        dump_json(cell / "result.json", record)
        try:
            record_verdict(record)
        except Exception as exc:  # tracking never decides a cell
            print(f"[mlflow] verdict logging failed: {type(exc).__name__}: {exc}",
                  flush=True)
    print(
        json.dumps(
            {
                "label": spec["label"],
                "passed": record["passed"],
                "error": record.get("error"),
            }
        )
    )
    return 0 if record["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
