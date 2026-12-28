#!/usr/bin/env python3
"""Time gpridge 0.5.0 on one panel system.

The reactant and product files are the shared seeded start from h2h/start.py.
Baker runs the band. Birkholz runs that band and then the dimer from the
band's highest-energy image, with the same orientation file. Thread counts
are one, matching OMP_NUM_THREADS. Oracle calls to convergence are the force
calls. The binary's own Elapsed time is the search without model load.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import signal
import subprocess
import sys
import time
import traceback
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_one import (  # noqa: E402
    FMAX,
    kabsch_rmsd,
    make_backend,
    plain,
    prepare,
    read_con,
)
from start import (  # noqa: E402
    emit,
    evaluate_placed,
    harness_fault,
    write_con,
    write_orientation,
)

GPRN = Path("/src/runtime/build-native/gprn")
GPRD = Path("/src/runtime/build-native/gprd")
VERSION = "gpridge 0.5.0"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases", type=Path, required=True)
    parser.add_argument("--system", required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--model-root", type=Path, required=True)
    args = parser.parse_args()

    cases = json.loads(args.cases.read_text())
    case = next(row for row in cases if row["system"] == args.system)
    args.work.mkdir(parents=True, exist_ok=True)
    os.chdir(args.work)
    prepare_process()

    record = {
        "system": case["system"],
        "set": case["set"],
        "label": case["label"],
        "method": "gpridge",
        "code": "gpridge",
        "version": VERSION,
        "seed": args.seed,
        "backend": "uma",
        "fmax_eV_A": FMAX,
        "charge": case["charge"],
        "spin": case["spin"],
        "box_A": case["box"],
        "converged": False,
        "growth_calls": None,
        "refinement_calls": None,
        "force_calls": None,
        "validation_calls": None,
        "wall_s": None,
        "search_wall_s": None,
        "saddle_energy": None,
        "delta_E_vs_panel": None,
        "rmsd_A": None,
        "n_imag": None,
        "n_unresolved": None,
        "error": None,
        "harness_fault": False,
        "displacement_A": 0.0,
        "path_initialization": "idpp",
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS", ""),
    }
    started = time.perf_counter()
    texts = []
    try:
        reactant = prepare(read_con(case["reactant"]), case)
        product = prepare(read_con(case["product"]), case)
        emit("OMP_NUM_THREADS", os.environ.get("OMP_NUM_THREADS", ""))
        emit("linalg_threads", 1)
        emit("kernel_threads", 1)
        emit("seed", 42)
        emit("repeat", args.seed)
        digest = hashlib.sha256(np.asarray(reactant.positions).tobytes()).hexdigest()
        emit("reactant_positions_sha256", digest)
        emit("path_initialization", "gpridge-sidpp")
        record["path_initialization"] = "gpridge-sidpp"
        record["reactant_positions_sha256"] = digest
        write_con(case["reactant"], reactant.positions, args.work / "reactant.con")
        write_con(case["product"], product.positions, args.work / "product.con")

        band_wall, band_text, band_code = launch(band_command(args, case), args.work)
        texts.append(band_text)
        (args.work / "gprn.log").write_text(band_text)
        band = parse_stage(band_text)
        emit("gprn_exit", band_code)
        emit("gprn_oracle_calls", band["calls"])
        emit("gprn_elapsed_s", band["elapsed"])
        emit("gprn_wall_s", band_wall)
        if band_code != 0 and harness_fault(band_text):
            raise RuntimeError("UMA engine fault in gprn")
        if band["calls"] is None:
            raise RuntimeError(f"gprn exit {band_code} produced no oracle-call count")

        dimer_calls = 0
        dimer_elapsed = 0.0
        dimer_wall = 0.0
        dimer_code = 0
        saddle_positions = climbing_positions(args.work / "band.con", band["image"])
        record["growth_calls"] = band["calls"]
        record["refinement_calls"] = None if case["set"] == "birkholz" else 0
        if case["set"] == "birkholz":
            archive = args.work / "obs-archive"
            if not (archive / "kernel.txt").exists():
                kernels = list(args.work.rglob("kernel.txt"))
                if kernels:
                    archive = kernels[0].parent
            if not (archive / "kernel.txt").exists():
                raise RuntimeError("band did not write an observation archive")
            tangent = band_tangent(args.work / "band.h5", band["image"])
            write_orientation(args.work / "direction.dat", tangent)
            write_con(case["reactant"], saddle_positions, args.work / "pos.con")
            params = write_dimer_params(args.work / "params.bin", reactant_cell(args.work / "reactant.con", float(case["box"])))
            dimer_wall, dimer_text, dimer_code = launch(dimer_command(args, case, archive, params), args.work)
            texts.append(dimer_text)
            (args.work / "gprd.log").write_text(dimer_text)
            dimer = parse_stage(dimer_text)
            dimer_elapsed = dimer["elapsed"] or 0.0
            emit("gprd_exit", dimer_code)
            emit("gprd_oracle_calls", dimer["calls"])
            emit("gprd_elapsed_s", dimer["elapsed"])
            emit("gprd_wall_s", dimer_wall)
            if dimer_code != 0 and harness_fault(dimer_text):
                raise RuntimeError("UMA engine fault in gprd")
            if dimer["calls"] is None:
                spent = dimer_progress(dimer_text)
                record["refinement_calls"] = spent
                record["force_calls"] = int(band["calls"]) + (spent or 0)
                message = f"gprd exit {dimer_code} printed no Oracle calls (dimer total)"
                if spent is not None:
                    message += "; force_calls is a lower bound"
                raise RuntimeError(message)
            dimer_calls = dimer["calls"]
            record["refinement_calls"] = dimer_calls
            record["force_calls"] = int(band["calls"]) + int(dimer_calls)
            found = final_midpoint(dimer_text)
            if found is None:
                raise RuntimeError(f"gprd exit {dimer_code} printed no final midpoint")
            saddle_positions = found

        force_calls = int(band["calls"]) + int(dimer_calls)
        binary_wall = band_wall + dimer_wall
        stencil_calls, stencil_wall = stencil("\n".join(texts))
        search_wall, covered, model_load = clock(band_text, band_wall)
        if case["set"] == "birkholz":
            extra_search, extra_covered, extra_model = clock(dimer_text, dimer_wall)
            search_wall += extra_search
            covered += extra_covered
            model_load += extra_model
        record["force_calls"] = force_calls
        record["search_wall_s"] = search_wall
        record["binary_wall_s"] = binary_wall
        record["model_load_s"] = model_load
        emit("force_calls", force_calls)
        emit("search_wall_s", search_wall)
        emit("binary_wall_s", binary_wall)
        emit("model_load_s", model_load)
        emit("stencil_calls", stencil_calls)
        emit("stencil_wall_s", stencil_wall)

        model_started = time.perf_counter()
        backend = make_backend(argparse.Namespace(backend="uma", model_root=args.model_root), case, reactant)
        second_load = time.perf_counter() - model_started
        emit("validation_model_load_s", second_load)
        saddle = prepare(read_con(case["reactant"]), case)
        saddle.set_positions(saddle_positions)
        from ase.calculators.calculator import Calculator, all_changes

        class CountOnce(Calculator):
            implemented_properties = ["energy", "forces"]

            def __init__(self):
                super().__init__()
                self.calls = 0

            def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
                if atoms is None:
                    atoms = self.atoms
                probe = atoms.copy()
                probe.set_cell([float(case["box"])] * 3)
                probe.set_pbc(False)
                super().calculate(atoms, properties, system_changes)
                evaluate_placed(backend, probe, float(case["box"]))
                self.results.update(backend.results)
                self.calls += 1

        counter = CountOnce()
        saddle.calc = counter
        validation_started = time.perf_counter()
        from check import judge
        stencil_path = args.work / "oracle-stencil.json"
        if stencil_path.is_file():
            case = dict(case)
            case["oracle_stencil"] = str(stencil_path)
        verdict = judge(saddle, reactant, product, case)
        validation_wall = time.perf_counter() - validation_started
        record["saddle_energy"] = float(saddle.get_potential_energy())
        record["rmsd_A"] = kabsch_rmsd(saddle.positions, read_con(case["panel_saddle"]).positions)
        record.update({key: value for key, value in verdict.items() if key != "connectivity"})
        if verdict["connectivity"]:
            record.update({key: verdict["connectivity"][key] for key in (
                "eon_version", "minimizer", "forward_steps", "reverse_steps",
                "connected_same_endpoints", "rmsd_forward_reactant",
                "rmsd_forward_product", "rmsd_reverse_reactant", "rmsd_reverse_product")})
        record["validation_calls"] = int(stencil_calls) + int(counter.calls)
        record["converged"] = verdict["passed"]
        record["error"] = verdict["error"]
        emit("validation_calls", record["validation_calls"])
        emit("hessian_step_A", record.get("hessian_step_A"))
        emit("validation_wall_s", validation_wall)
        record["validation_wall_s"] = validation_wall
        record["validation_model_load_s"] = second_load
        record["wall_without_model_load_s"] = covered + validation_wall
        record["wall_with_model_load_s"] = model_load + record["wall_without_model_load_s"]
    except Exception as exc:
        record["error"] = f"{type(exc).__name__}: {exc}"
        record["traceback"] = traceback.format_exc()
        blob = record["error"] + "\n" + record["traceback"] + "\n" + "\n".join(texts)
        if harness_fault(blob):
            record["harness_fault"] = True
            record["converged"] = None
            record["error"] = "harness_fault: " + record["error"]
    wall_s = time.perf_counter() - started
    record["wall_s"] = wall_s
    if record.get("wall_with_model_load_s") is None:
        record["wall_with_model_load_s"] = wall_s
    if record.get("wall_without_model_load_s") is None and record.get("model_load_s") is not None:
        record["wall_without_model_load_s"] = record["wall_with_model_load_s"] - record["model_load_s"]
    emit("model_load_s", record.get("model_load_s"))
    emit("wall_with_model_load_s", record["wall_with_model_load_s"])
    emit("wall_without_model_load_s", record.get("wall_without_model_load_s"))
    emit("force_calls", record.get("force_calls"))
    emit("harness_fault", record["harness_fault"])
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(plain(record), indent=2) + "\n")
    print(json.dumps({key: record.get(key) for key in (
        "system", "method", "seed", "converged", "force_calls", "wall_s",
        "wall_without_model_load_s", "saddle_energy", "delta_E_vs_panel", "n_imag", "error")}))
    return 0 if record["converged"] else 1


def prepare_process() -> None:
    os.environ.setdefault("OMPI_MCA_ess", "singleton")
    os.environ.setdefault("OMPI_MCA_btl", "self")
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("MKL_NUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    libs = os.environ["H2H_LIBPATH"]
    current = os.environ.get("LD_LIBRARY_PATH", "")
    if "/src/libs" not in current.split(":"):
        os.environ["LD_LIBRARY_PATH"] = libs + (":" + current if current else "")
    os.environ["PATH"] = "/src/capnp/bin:" + os.environ.get("PATH", "")
    os.environ.setdefault("RGSADDLE_LIBRARY", "/src/runtime/build-native/lib/librgsaddle.so")


def band_command(args, case) -> list[str]:
    baker = case["set"] == "baker"
    model = Path(args.model_root) / case["model"]
    command = [
        str(GPRN),
        "--reactant", str(args.work / "reactant.con"),
        "--product", str(args.work / "product.con"),
        "--nebmode", "gp_oie",
        "--use-mmf", "false",
        "--nimages", "18",
        "--converged-force", "0.0514221" if baker else "0.1",
        "--max-iterations", "1000" if baker else "200",
        "--max-wall-seconds", "14400" if baker else "900",
        "--climbing-image-converged-only", "true",
        "--climbing-image", "true",
        "--ci-index-certificate", "false",
        "--band-refinements", "1" if baker else "0",
        "--band-certificate-force-scale", "0.0",
        "--idpp", "true",
        "--sidpp", "true",
        "--sidpp-geodesic", "true",
        "--gp-manifold-chart", "false",
        "--gp-active-posterior", "true",
        "--gp-environment-residuals", "false",
        "--gp-prior-mean-statistic", "max",
        "--gp-pair-cutoff", "0.0",
        "--gp-pair-cutoff-width", "0.0",
        "--potential", "uma",
        "--model", str(model),
        "--task-name", case["task"],
        "--uma-charge", str(case["charge"]),
        "--uma-spin", str(case["spin"]),
        "--device", "cpu",
        "--gp-nonperiodic", "true",
        "--dimer-kappa-beta", "5.0",
        "--gp-model-profile", "gprd_zbl",
        "--gp-zbl-prior-mean", "true",
        "--gp-learn-noise", "false",
        "--seed-full-chain", "true",
        "--geometric-spring", "false",
        "--spring-constant", "5.0",
        "--ls-prior", "true",
        "--uncertainty-mode", "map",
        "--hyperparameter-mode", "rgmin:lbfgs",
        "--neb-band-engine", "rg-lbfgs",
        "--gp-adaptive-prune", "true",
        "--gp-adaptive-prune-max", "128",
        "--gp-hssvd", "false",
        "--linalg-threads", "1",
        "--kernel-threads", "1",
        "--linalg-mode", "library",
        "--seed", "42",
        "--gp-observation-archive", "auto",
        "--output", str(args.work / "band.h5"),
        "--write-con", str(args.work / "band.con"),
        "--gp-drift-budget", "true" if baker else "false",
        "--kernel-support-freezes-band", "false" if baker else "true",
        "--band-midpoint-certificate", "false",
        "--gp-report-level", "1",
    ]
    types = Path(os.environ["GPR_ENV_TYPES"]) / f"{case['label']}.types.dat"
    if types.is_file():
        command.extend(["--gp-environment-types", str(types)])
    if baker:
        command.extend(["--mmf-handoff-policy", "gp-band-fallback"])
    if not baker:
        command.extend([
            "--theta-shift-skip-auto", "true",
            "--gp-anneal-stage", "true",
            "--gp-anneal-budget", "0",
            "--gp-anneal-every", "0",
        ])
    return command


def reactant_cell(path: Path, fallback: float) -> float:
    """Published dimer cell is the reactant CON cell, not the panel box."""
    import readcon
    frame = readcon.read_first_frame(str(path))
    cell = np.asarray(frame.cell, dtype=float).ravel()
    edge = float(cell[0])
    if edge > 0.0:
        return edge
    return float(fallback)


def write_dimer_params(dest: Path, box: float) -> Path:
    """Published 0.5.0 dimer config, cell taken from the reactant CON."""
    import sys
    import tomllib
    import capnp
    sys.path.insert(0, "/src/gpridge-src/scripts")
    from prepare_petmad_assets import populate_message_from_toml
    schema = capnp.load("/src/gpridge-src/schema/gprd_params.capnp")
    toml = Path(__file__).resolve().parents[2] / "umaRuns/params/paper_c555918f7.toml"
    parameters = tomllib.loads(toml.read_text())
    parameters["cellDimensions"] = [box, 0.0, 0.0, 0.0, box, 0.0, 0.0, 0.0, box]
    parameters["problem"]["finalConvergenceForce"] = 0.0514221
    message = populate_message_from_toml(parameters, schema)
    with dest.open("wb") as handle:
        message.write(handle)
    return dest


def dimer_command(args, case, archive: Path, params: Path) -> list[str]:
    model = Path(args.model_root) / case["model"]
    return [
        str(GPRD),
        "--pos", str(args.work / "pos.con"),
        "--orient", str(args.work / "direction.dat"),
        "--gp-active-posterior", "true",
        "--gp-environment-residuals", "false",
        "--theta-shift-skip-auto", "true",
        "--gp-prior-mean-statistic", "max",
        "--gp-pair-cutoff", "0.0",
        "--gp-pair-cutoff-width", "0.0",
        "--potential", "uma",
        "--model", str(model),
        "--task-name", case["task"],
        "--uma-charge", str(case["charge"]),
        "--uma-spin", str(case["spin"]),
        "--device", "cpu",
        "--gp-nonperiodic", "true",
        "--dimer-kappa-beta", "5.0",
        "--uncertainty-mode", "map",
        "--hyperparameter-mode", "rgmin:lbfgs",
        "--gp-variance-subset", "auto",
        "--gp-anneal-stage", "true",
        "--gp-anneal-budget", "0",
        "--gp-anneal-every", "0",
        "--gp-model-profile", "gprd_zbl",
        "--gp-zbl-prior-mean", "true",
        "--gp-hssvd", "false",
        "--gp-no-output-norm", "true",
        "--linalg-threads", "1",
        "--kernel-threads", "1",
        "--linalg-mode", "library",
        "--gp-observation-archive", "auto",
        "--config", str(params),
        "--dimer-index-recovery", "true",
        "--gp-seed-archive", str(archive),
        "--gp-seed-noise", "archive",
        "--report-level", "1",
        "--oracle-stencil", str(args.work / "dimer-stencil.json"),
        "--oracle-stencil-step", "0.01",
    ]


BINARY_LIMIT_S = 14400


_TIMEOUT_MARK = "exceeded wall limit\n"
_CUT_TIMEOUT_MARK = "exceeded wall limit after an unfinished line\n"
_CUT_EXIT_MARK = "exited after an unfinished line\n"


def _finished_lines(text: str) -> str:
    cut_timeout = _CUT_TIMEOUT_MARK.strip()
    cut_exit = _CUT_EXIT_MARK.strip()
    if cut_timeout not in text and cut_exit not in text:
        return text
    raw_lines = text.split("\n")
    kept = []
    last = len(raw_lines) - 1
    for index, raw in enumerate(raw_lines):
        stripped = raw.rstrip("\r")
        if stripped == cut_timeout:
            if kept:
                kept.pop()
            kept.append(_TIMEOUT_MARK)
        elif stripped == cut_exit:
            if kept:
                kept.pop()
        else:
            kept.append(raw + ("\n" if index < last else ""))
    return "".join(kept)


def launch(command: list[str], work: Path):
    command = [
        "mpirun", "--np", "1", "--bind-to", "core",
        *command,
    ]
    emit("command", " ".join(command))
    emit("binary_limit_s", BINARY_LIMIT_S)
    env = os.environ.copy()
    env.pop("OMPI_MCA_ess", None)
    env["OMPI_MCA_btl"] = "self,vader"
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    started = time.perf_counter()
    proc = subprocess.Popen(
        command, cwd=work, env=env,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace",
        start_new_session=True,
    )
    try:
        output, _ = proc.communicate(timeout=BINARY_LIMIT_S)
        code = proc.returncode
        output = output or ""
        if code != 0 and output and not output.endswith("\n"):
            output = output + "\n" + _CUT_EXIT_MARK
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGTERM)
        try:
            output, _ = proc.communicate(timeout=30)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            output, _ = proc.communicate()
        code = 124
        output = output or ""
        if output and not output.endswith("\n"):
            output = output + "\n" + _CUT_TIMEOUT_MARK
        else:
            output = output + _TIMEOUT_MARK
    wall = time.perf_counter() - started
    sys.stdout.write(output or "")
    sys.stdout.flush()
    return wall, output or "", code


def parse_stage(text: str) -> dict:
    text = _finished_lines(text)
    calls = None
    elapsed = None
    image = None
    converged = None
    for line in text.splitlines():
        if line.startswith("Oracle calls (to convergence):") or line.startswith("Oracle calls (dimer total):"):
            calls = int(line.split(":", 1)[1].split()[0])
        elif line.startswith("Elapsed time:"):
            elapsed = float(line.split(":", 1)[1].strip().rstrip("s"))
        elif line.startswith("Max-energy image index:"):
            image = int(line.split(":", 1)[1].strip())
        elif line.startswith("Converged:"):
            converged = line.split(":", 1)[1].strip() == "yes"
    return {"calls": calls, "elapsed": elapsed, "image": image, "converged": converged}


def dimer_progress(text: str) -> int | None:
    text = _finished_lines(text)
    found = [int(value) for value in re.findall(r"oracle_calls=(\d+)", text)]
    for hit in re.findall(
        r"total number of image evaluations:\s*(\d+)|\((\d+) image evaluations\)", text
    ):
        found.append(int(hit[0] or hit[1]))
    return max(found) if found else None


def clock(text: str, process_wall: float):
    """Search time, search plus in-binary validation, and model load.

    gprn prints the stencil before Elapsed time, so that elapsed value already
    contains the stencil. gprd prints Elapsed time first. The order decides
    whether the stencil wall is added again.
    """
    text = _finished_lines(text)
    parsed = parse_stage(text)
    _, stencil_wall = stencil(text)
    elapsed = float(parsed["elapsed"] or 0.0)
    stencil_at = text.find("Cartesian validation stencil:")
    elapsed_at = text.find("Elapsed time:")
    if stencil_at >= 0 and elapsed_at >= 0 and stencil_at < elapsed_at:
        return max(0.0, elapsed - stencil_wall), elapsed, process_wall - elapsed
    return elapsed, elapsed + stencil_wall, process_wall - elapsed - stencil_wall


def stencil(text: str) -> tuple[int, float]:
    text = _finished_lines(text)
    calls = 0
    wall = 0.0
    for match in re.finditer(r"calls=(\d+)\s+wall_s=([0-9.eE+-]+)", text):
        calls += int(match.group(1))
        wall += float(match.group(2))
    return calls, wall


def band_tangent(path: Path, index):
    import h5py
    if index is None or index < 1:
        raise RuntimeError("band peak has no neighboring images")
    with h5py.File(path, "r") as handle:
        left = np.asarray(handle[f"/converged/{index - 1}/positions"], dtype=float)
        right = np.asarray(handle[f"/converged/{index + 1}/positions"], dtype=float)
    tangent = (right - left).reshape(-1, 3)
    norm = np.linalg.norm(tangent)
    if not np.isfinite(norm) or norm == 0:
        raise RuntimeError("band peak has no finite tangent")
    return tangent / norm


def climbing_positions(path: Path, index):
    import readcon
    frames = list(readcon.iter_con(str(path)))
    if not frames:
        raise RuntimeError(f"band wrote no frames to {path.name}")
    chosen = frames[index] if index is not None and 0 <= index < len(frames) else frames[0]
    return np.array([[atom.x, atom.y, atom.z] for atom in chosen.atoms], dtype=float)


def final_midpoint(text: str):
    text = _finished_lines(text)
    complete = None
    rows: list[str] = []
    reading = False
    for line in text.splitlines():
        if line.startswith("Final midpoint coordinates"):
            reading = True
            rows = []
            continue
        if line.startswith("End of final midpoint coordinates"):
            if reading and rows:
                complete = [[float(part) for part in row.split()] for row in rows]
            reading = False
            rows = []
            continue
        if line == _TIMEOUT_MARK.strip():
            reading = False
            rows = []
            continue
        if reading:
            if not line.split():
                continue
            rows.append(line)
    if not complete:
        return None
    return np.asarray(complete, dtype=float)


if __name__ == "__main__":
    sys.exit(main())
