# /// script
# requires-python = ">=3.11"
# dependencies = ["readcon-chemfiles==0.17.1", "pyyaml"]
# ///
"""Classical eOn arms on the Baker and Birkholz panels.

Climbing-image NEB is ``climbing_image_method``. OCI-NEB is that flag
plus ``ci_mmf`` (the hybrid min-mode walk on the climbing image). The
client is reviewed eOn 3.5.0, source 094df5bb. OCI triggers at
``max(baseline * ci_mmf_after_rel, 2 * force_tolerance)``. eOn 3.2.0
at 8948d860 still ORs ``ci_mmf_after`` with the relative factor. A run
on that client is diagnostic, not a matched timing.

The ordinary dimer is ``[Dimer] improved = false``. ``opt_method`` is
the rotation optimizer (cg, sd, lbfgs). The value ``improved`` is not
an optimizer name on this client. Its start is the publication
seed-band peak, not a Cartesian midpoint of the endpoints.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import yaml

NEB_METHODS = ("plain", "cineb", "ocineb")
DIMER_METHOD = "dimer"
# Pinned in the earlier eOn UMA mint. Recorded, not a tolerance.
DEFAULT_SEED = 706253457

# GP band force cut is the max force on one atom, not the 3N norm.
CONVERGENCE_METRIC = "max_atom"

# Frontiers in Chemistry 14, 1807063 (2026), Table 1.
OCI_PARAMETERS = {"ci_mmf_after_rel": 0.31, "ci_mmf_angle": 0.85}


class MethodError(ValueError):
    pass


def classify(climbing_image: bool, ci_mmf: bool) -> str:
    """Name the band the two flags actually run.

    ``ci_mmf`` without the climbing image does not run the hybrid walk:
    the controller returns before the dimer unless the climbing image
    is active. That combination is not OCI-NEB.
    """
    if ci_mmf and not climbing_image:
        raise MethodError(
            "ci_mmf without climbing_image_method does not run OCI-NEB"
        )
    if ci_mmf:
        return "ocineb"
    if climbing_image:
        return "cineb"
    return "plain"


def flags_for(method: str) -> dict[str, bool]:
    if method == "plain":
        climbing, mmf = False, False
    elif method == "cineb":
        climbing, mmf = True, False
    elif method == "ocineb":
        climbing, mmf = True, True
    else:
        raise MethodError(
            f"{method!r} is not a Baker band; use plain, cineb, or ocineb"
        )
    if classify(climbing, mmf) != method:
        raise MethodError(method)
    return {"climbing_image_method": climbing, "ci_mmf": mmf}


def _ini_bool(value: bool) -> str:
    return "true" if value else "false"


def _potential_lines(model: str, engine: str, charge: int, spin: int,
                     task: str) -> list[str]:
    return [
        "[Potential]",
        "potential = rgpot",
        "[RgpotPot]",
        "backend = uma",
        f"model_path = {model}",
        f"task_name = {task}",
        f"charge = {charge}",
        f"multiplicity = {spin}",
        f"engine_path = {engine}",
    ]


def _optimizer_lines(fmax: float, max_iterations: int, max_move: float) -> list[str]:
    return [
        "[Optimizer]",
        "opt_method = lbfgs",
        f"max_iterations = {max_iterations}",
        f"max_move = {max_move}",
        f"converged_force = {fmax}",
        f"convergence_metric = {CONVERGENCE_METRIC}",
    ]


def neb_ini(method: str, *, model: str, engine: str, charge: int, spin: int,
            images: int, fmax: float, max_iterations: int, max_move: float,
            spring: float, k_min: float, k_max: float, task: str,
            seed: int, ci_after_rel: float | None = None,
            dimer_converged_angle: float | None = None) -> str:
    """INI for one Baker band. Both climbing flags are always written.

    Omitting ``climbing_image_method`` leaves the client default, which
    is on, so a plain band would be recorded as CI-NEB.
    """
    flags = flags_for(method)
    lines = [
        "[Main]",
        "job = nudged_elastic_band",
        f"random_seed = {seed}",
        *_potential_lines(model, engine, charge, spin, task),
        *_optimizer_lines(fmax, max_iterations, max_move),
        "[Nudged Elastic Band]",
        f"images = {images}",
        f"spring = {spring}",
        "energy_weighted = true",
        f"ew_ksp_min = {k_min}",
        f"ew_ksp_max = {k_max}",
        "initializer = sidpp",
        "minimize_endpoints = false",
        f"climbing_image_method = {_ini_bool(flags['climbing_image_method'])}",
        "climbing_image_converged_only = true",
        f"ci_mmf = {_ini_bool(flags['ci_mmf'])}",
        f"converged_force = {fmax}",
        "",
    ]
    if flags["ci_mmf"]:
        lines[-1:-1] = [f"{key} = {value}" for key, value in OCI_PARAMETERS.items()]
    if ci_after_rel is not None:
        lines[-1:-1] = ["ci_after = 0.0", f"ci_after_rel = {ci_after_rel}"]
    if dimer_converged_angle is not None:
        lines.extend(["[Dimer]", f"converged_angle = {dimer_converged_angle}", ""])
    return "\n".join(lines)


def dimer_ini(*, model: str, engine: str, charge: int, spin: int, fmax: float,
              max_iterations: int, max_move: float, task: str, seed: int,
              displace_magnitude: float) -> str:
    """Ordinary dimer. ``improved = false`` selects it; rotation stays CG."""
    lines = [
        "[Main]",
        "job = saddle_search",
        f"random_seed = {seed}",
        *_potential_lines(model, engine, charge, spin, task),
        *_optimizer_lines(fmax, max_iterations, max_move),
        "[Saddle Search]",
        "min_mode_method = dimer",
        "client_displace_type = load",
        f"displace_magnitude = {displace_magnitude}",
        f"converged_force = {fmax}",
        "[Dimer]",
        "improved = false",
        "opt_method = cg",
        "",
    ]
    return "\n".join(lines)


def aiida_sections(method: str, *, model: str, engine: str, charge: int,
                   spin: int, images: int, fmax: float, max_iterations: int,
                   max_move: float, spring: float, k_min: float, k_max: float,
                   task: str, seed: int,
                   displace_magnitude: float = 0.1,
                   ci_after_rel: float | None = None,
                   dimer_converged_angle: float | None = None) -> dict:
    """The same flags the INI writer emits, as the AiiDA parameter dict."""
    potential = {
        "Potential": {"potential": "rgpot"},
        "RgpotPot": {
            "backend": "uma",
            "model_path": str(model),
            "task_name": task,
            "charge": charge,
            "multiplicity": spin,
            "engine_path": str(engine),
        },
        "Optimizer": {
            "opt_method": "lbfgs",
            "max_iterations": max_iterations,
            "max_move": max_move,
            "converged_force": fmax,
            "convergence_metric": CONVERGENCE_METRIC,
        },
        "Main": {"random_seed": seed},
    }
    if method in NEB_METHODS:
        flags = flags_for(method)
        potential["Nudged Elastic Band"] = {
            "images": images,
            "spring": spring,
            "energy_weighted": True,
            "ew_ksp_min": k_min,
            "ew_ksp_max": k_max,
            "initializer": "sidpp",
            "minimize_endpoints": False,
            "climbing_image_method": flags["climbing_image_method"],
            "climbing_image_converged_only": True,
            "ci_mmf": flags["ci_mmf"],
            "converged_force": fmax,
        }
        if flags["ci_mmf"]:
            potential["Nudged Elastic Band"].update(OCI_PARAMETERS)
        if ci_after_rel is not None:
            potential["Nudged Elastic Band"].update(
                ci_after=0.0, ci_after_rel=ci_after_rel,
            )
        if dimer_converged_angle is not None:
            potential["Dimer"] = {"converged_angle": dimer_converged_angle}
        return potential
    if method == DIMER_METHOD:
        potential["Saddle Search"] = {
            "min_mode_method": "dimer",
            "client_displace_type": "load",
            "displace_magnitude": displace_magnitude,
            "converged_force": fmax,
        }
        potential["Dimer"] = {"improved": False, "opt_method": "cg"}
        return potential
    raise MethodError(method)


def parse_results_dat(text: str) -> dict[str, str]:
    """``results.dat`` is ``value key``, and the value may contain spaces.

    The key is the last token. Splitting on the first space turns
    ``Too many iterations termination_reason_text`` into a key that
    never matches.
    """
    parsed: dict[str, str] = {}
    for line in text.splitlines():
        parts = line.split()
        if len(parts) < 2:
            continue
        key = parts[-1]
        value = line[:line.rfind(key)].strip()
        if value:
            parsed[key] = value
    return parsed


def _as_int(value: str | None) -> int | None:
    if value is None:
        return None
    try:
        return int(float(value))
    except ValueError:
        return None


def pin_validator_path(cfg: dict) -> None:
    """Expose the pinned tools for seed extraction and native validation."""
    python = (cfg.get("eon_client") or {}).get("validator_python")
    prefix = (cfg.get("runtime") or {}).get("prefix")
    if python:
        bindir = str(Path(python).resolve().parent)
    elif prefix:
        bindir = str(Path(prefix) / "bin")
    else:
        return
    current = os.environ.get("PATH", "")
    parts = [part for part in current.split(os.pathsep) if part]
    if bindir not in parts:
        os.environ["PATH"] = os.pathsep.join([bindir, *parts])


def pin_source_root(cfg: dict) -> None:
    """Point the native validator at its source before that module is imported.

    ``run_native_case`` freezes ``GPR_SOURCE_ROOT`` at import. A later
    ``setdefault`` cannot move it. The campaign pin replaces any inherited
    value. Birkholz staging imports that module while it checks the
    retained peak, which is before validation.
    """
    source = cfg.get("native_source")
    if source:
        os.environ["GPR_SOURCE_ROOT"] = str(source)


def total_oracle_calls(search_total, seed_preparation, validation_calls):
    """Search plus validation, plus a seed band only when that band exists.

    Baker has no seed band, so a missing ``seed_preparation`` is omitted.
    A retained band whose call count is unfinished stays null, and then
    the total stays null. A missing search or validation count stays null.
    None of these are recorded as zero.
    """
    parts = [search_total, validation_calls]
    if seed_preparation is not None:
        parts.append(seed_preparation.get("calls"))
    if any(part is None for part in parts):
        return None
    return sum(parts)


def phase_calls(parsed: dict[str, str] | None) -> dict[str, int | None]:
    """Split preparation from the search. Missing results are not zero.

    A preflight failure has no ``results.dat``. Recording that as zero
    calls would invent a speedup. An explicit count in a written file
    is kept, including a real zero.
    """
    if not parsed:
        return {"total": None, "search": None, "preparation": None}
    total = _as_int(parsed.get("total_force_calls"))
    search = _as_int(parsed.get("force_calls_neb"))
    if search is None:
        search = _as_int(parsed.get("force_calls_saddle"))
    preparation = None
    if total is not None and search is not None and total >= search:
        preparation = total - search
    return {"total": total, "search": search, "preparation": preparation}


def neb_barrier_eV(parsed: dict[str, str]) -> float | None:
    """Max image energy. The client already subtracts image 0."""
    values = []
    for key, raw in parsed.items():
        if key.startswith("image") and key.endswith("_energy"):
            try:
                values.append(float(raw))
            except ValueError:
                continue
    if not values:
        return None
    return max(values)


def client_failure(log_text: str) -> str | None:
    """The last oracle or client error, when the process died before results.dat."""
    for line in reversed(log_text.splitlines()):
        text = line.strip()
        if not text:
            continue
        if ("Error:" in text or "unhandled exception" in text
                or text.startswith("rgpot_engine_force")):
            return text[:400]
    return None


def banner_method(log_text: str) -> dict[str, str | None]:
    """Read the client's own CI and OCI lines, when the log has them."""
    found = {"climbing_image": None, "ocineb": None}
    for line in log_text.splitlines():
        if "Climbing Image (CI)" in line and ":" in line:
            found["climbing_image"] = line.rsplit(":", 1)[-1].strip()
        if "Hybrid MMF (OCINEB)" in line and ":" in line:
            found["ocineb"] = line.rsplit(":", 1)[-1].strip()
    return found


def banner_matches(method: str, banner: dict[str, str | None]) -> bool | None:
    if banner["climbing_image"] is None and banner["ocineb"] is None:
        return None
    expect = {
        "plain": ("DISABLED", "DISABLED"),
        "cineb": ("ENABLED", "DISABLED"),
        "ocineb": ("ENABLED", "ENABLED"),
    }[method]
    return (banner["climbing_image"], banner["ocineb"]) == expect


def load_config(path: Path) -> dict:
    return yaml.safe_load(path.read_text())


def numerics(cfg: dict) -> dict:
    return cfg["numerics"]


def census_by_label(path: Path) -> dict[str, dict]:
    document = json.loads(path.read_text())
    return {row["label"]: row for row in document["systems"]}


def task_rows(cfg: dict, *, only_set: str | None = None,
              only_label: str | None = None,
              only_method: str | None = None) -> list[dict]:
    rows = []
    for set_name in ("baker", "birkholz"):
        if only_set and set_name != only_set:
            continue
        block = cfg[set_name]
        systems = census_by_label(Path(block["census"]))
        labels = block.get("labels") or list(systems)
        for label in labels:
            if only_label and label != only_label:
                continue
            if label not in systems:
                raise SystemExit(f"{set_name}: census has no {label}")
            for method in block["methods"]:
                if only_method and method != only_method:
                    continue
                system = systems[label]
                rows.append({
                    "set": set_name,
                    "label": label,
                    "method": method,
                    "charge": int(system["charge"]),
                    "spin": int(system["spin"]),
                    "endpoints": block["endpoints"],
                    "model": str(Path(block["models"])
                                 / block["model_template"].format(label=label)),
                })
    return rows


def _rebox(frame, box: float):
    import readcon as rc

    cell = [float(value) for value in frame.cell]
    if all(value == 0.0 for value in cell):
        cell = [box, box, box]
    return rc.ConFrame(cell, list(frame.angles), frame.atoms,
                       prebox_header=frame.prebox_header,
                       postbox_header=frame.postbox_header,
                       metadata=frame.metadata), cell


def stage_endpoints(reactant: Path, product: Path, dest: Path,
                    box: float) -> list[float]:
    """Write the pair with readcon. A zero cell becomes ``box``."""
    import readcon as rc

    left = rc.read_first_frame(str(reactant))
    right = rc.read_first_frame(str(product))
    if len(left.atoms) != len(right.atoms):
        raise ValueError(
            f"atom count {len(left.atoms)} vs {len(right.atoms)}"
        )
    for index, (a, b) in enumerate(zip(left.atoms, right.atoms)):
        if a.symbol != b.symbol:
            raise ValueError(f"atom {index} is {a.symbol} then {b.symbol}")
    boxed_left, cell = _rebox(left, box)
    boxed_right, other = _rebox(right, box)
    if cell != other:
        raise ValueError(f"cells differ: {cell} vs {other}")
    dest.mkdir(parents=True, exist_ok=True)
    rc.write_con(str(dest / "reactant.con"), [boxed_left], precision=17)
    rc.write_con(str(dest / "product.con"), [boxed_right], precision=17)
    return cell


def write_cell_inputs(task: dict, dest: Path, num: dict, engine: str,
                      retained_root: Path | None = None) -> dict | None:
    endpoints = Path(task["endpoints"]) / task["label"]
    cell = stage_endpoints(
        endpoints / "reactant.con", endpoints / "product.con", dest,
        float(num["molecular_box_A"]),
    )
    common = dict(
        model=task["model"], engine=engine, charge=task["charge"],
        spin=task["spin"], fmax=float(num["fmax"]),
        max_iterations=int(num["max_iterations"]),
        max_move=float(num["max_move"]), task=num["task"],
        seed=int(num["random_seed"]),
    )
    seed = None
    if task["method"] == DIMER_METHOD:
        from eon_seed import stage_publication_seed

        seed = stage_publication_seed(
            Path(__file__).resolve().parents[3], task["label"],
            dest / "reactant.con", dest, float(num["displace_magnitude"]),
            retained_root=retained_root,
        )
        text = dimer_ini(
            **common, displace_magnitude=float(num["displace_magnitude"]),
        )
    else:
        text = neb_ini(
            task["method"], images=int(num["images"]),
            spring=float(num["spring"]), k_min=float(num["ew_ksp_min"]),
            k_max=float(num["ew_ksp_max"]),
            ci_after_rel=num.get("ci_after_rel"),
            dimer_converged_angle=num.get("dimer_converged_angle"), **common,
        )
    (dest / "config.ini").write_text(text)
    (dest / "cell.json").write_text(json.dumps({
        "cell_A": cell, **task,
    }, indent=2) + "\n")
    return seed


def _library_env(lib_dirs: list[str], extra_path: str | None = None,
                 threads: int | None = None) -> dict[str, str]:
    env = dict(os.environ)
    previous = env.get("LD_LIBRARY_PATH", "")
    parts = [part for part in [*lib_dirs, previous] if part]
    env["LD_LIBRARY_PATH"] = ":".join(parts)
    count = int(threads if threads is not None else os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    if count < 1:
        raise ValueError("oracle threads must be positive")
    env["OMP_NUM_THREADS"] = str(count)
    env["MKL_NUM_THREADS"] = env["OMP_NUM_THREADS"]
    env["OPENBLAS_NUM_THREADS"] = env["OMP_NUM_THREADS"]
    if extra_path:
        env["PATH"] = extra_path + os.pathsep + env.get("PATH", "")
    return env


def _terminate_client(proc) -> None:
    """Reap the client and terminate descendants in its private process group."""
    try:
        os.killpg(proc.pid, signal.SIGTERM)
    except ProcessLookupError:
        pass
    try:
        proc.wait(timeout=5)
    except subprocess.TimeoutExpired:
        pass
    finally:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        proc.wait()


def run_client(dest: Path, eonclient: str, lib_dirs: list[str],
               timeout: float, *, launcher=(), threads: int | None = None) -> dict:
    if isinstance(launcher, (str, bytes)) or any(
        not isinstance(arg, str) or not arg for arg in launcher
    ):
        raise ValueError("launcher must be an argument list")
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("client timeout must be finite and positive")
    argv = [*launcher, str(eonclient)]
    environment = _library_env(lib_dirs, threads=threads)
    stdout_path = dest / "eon.out"
    start = time.monotonic()
    timed_out = False
    rc = None
    with stdout_path.open("w") as handle:
        proc = subprocess.Popen(
            argv, cwd=dest, env=environment, start_new_session=True,
            stdout=handle, stderr=subprocess.STDOUT,
        )
        try:
            rc = proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            timed_out = True
            _terminate_client(proc)
        except BaseException:
            _terminate_client(proc)
            raise
    wall = time.monotonic() - start
    log_text = stdout_path.read_text(errors="replace") if stdout_path.exists() else ""
    results_path = dest / "results.dat"
    parsed = parse_results_dat(results_path.read_text()) if results_path.is_file() else None
    calls = phase_calls(parsed)
    term = parsed.get("termination_reason") if parsed else None
    return {
        "rc": rc,
        "timed_out": timed_out,
        "wall_s": wall,
        "argv": argv,
        "threading": {key: environment[key] for key in (
            "OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")},
        "termination_reason": term,
        "termination_reason_text": (
            parsed.get("termination_reason_text") if parsed else None
        ),
        "job_type": parsed.get("job_type") if parsed else None,
        "calls": calls,
        "barrier_eV": neb_barrier_eV(parsed) if parsed else None,
        "potential_energy_saddle": (
            float(parsed["potential_energy_saddle"])
            if parsed and "potential_energy_saddle" in parsed else None
        ),
        "potential_energy_initial": (
            float(parsed["potential_energy_reactant"])
            if parsed and "potential_energy_reactant" in parsed else None
        ),
        "banner": banner_method(log_text),
        "results_present": parsed is not None,
        "client_error": None if parsed is not None else client_failure(log_text),
    }


def candidate_geometry(dest: Path, method: str) -> Path | None:
    name = "saddle.con" if method == DIMER_METHOD else "sp.con"
    path = dest / name
    return path if path.is_file() else None


def run_validation(dest: Path, geometry: Path, task: dict, cfg: dict) -> dict:
    """Measured Hessian through ``validate_native_saddle``.

    The index is one resolved negative mode and zero unresolved modes,
    after the weak-mode refinement. A count of frequencies past 50 cm^-1
    is not that test. ``validation_calls`` is the native total, which
    includes the refinement oracle calls.
    """
    import shutil
    from types import SimpleNamespace

    pin_source_root(cfg)
    from run_native_case import validate_native_saddle

    build = cfg.get("native_build")
    if not build:
        raise ValueError("native_build is required; the 50 cm^-1 script is not a substitute")
    certificate = dest / "certificate"
    certificate.mkdir(exist_ok=True)
    shutil.copyfile(geometry, certificate / "pos.con")
    measured = {}
    spec = {
        "charge": task["charge"],
        "spin": task["spin"],
        "task": cfg["numerics"]["task"],
    }
    args = SimpleNamespace(
        build=Path(build),
        campaign_config={"potential": "uma", "oracle_device": "cpu"},
        timeout=float(cfg["validation"]["timeout_s"]),
        case_deadline=None,
    )
    start = time.monotonic()
    try:
        report = validate_native_saddle(
            args, spec, task["model"], cfg["eon_client"]["engine_path"],
            certificate, measured,
        )
        rc = 0
        reason = None
    except (OSError, ValueError, TimeoutError) as error:
        report = None
        rc = 1
        reason = str(error)
    wall = time.monotonic() - start
    run = measured.get("validation_run") or {}
    refinement = run.get("index_refinement") or {}
    return {
        "rc": rc,
        "wall_s": round(wall, 3),
        "calls": measured.get("validation_calls"),
        "refinement_calls": refinement.get("oracle_calls"),
        "report": report,
        "reason": reason,
        "entrypoint": "run_native_case.validate_native_saddle",
    }


def matched_success(task: dict, search: dict, validation: dict | None,
                    numerics: dict) -> dict:
    """Native acceptance. The eOn stop is reported and is not the decision."""
    from eon_acceptance import (
        decide, effective_force_norm, eon_optimizer_stop, paper_settings,
    )

    report = (validation or {}).get("report") or {}
    stopped = (
        search.get("rc") == 0 and search.get("termination_reason") == "0"
        and not search.get("timed_out")
    )
    # Both paper manifests pin max_force_on_atom. The Birkholz L2 default
    # applies only when a manifest omits force_norm, which these do not.
    metric = numerics.get("convergence_metric", "norm")
    settings = paper_settings(task["set"])
    if settings.get("force_norm") != "max_force_on_atom":
        raise ValueError("paper force_norm is not max_force_on_atom")
    accepted, _record = decide(task["set"], settings, report, stopped)
    # A 50 cm^-1 imaginary count is not the index. Unresolved modes reject.
    if report.get("n_unresolved_vibrational_modes") != 0:
        accepted = False
    if report.get("n_imaginary") != 1:
        accepted = False
    norm = effective_force_norm(task["set"], settings)
    force_key = {"l2": "force_l2_eV_per_A",
                 "max_force_on_atom": "max_force_eV_per_A"}.get(norm)
    return {
        "accepted": accepted,
        "matched_success": accepted,
        "optimizer_stop": eon_optimizer_stop(
            "neb" if task["method"] != DIMER_METHOD else "dimer",
            float(settings["force_tolerance"]), stopped,
            search.get("termination_reason"),
            search.get("termination_reason_text"), metric=metric,
        ),
        "force_norm": norm,
        "force": report.get(force_key) if force_key else None,
        "n_imaginary": report.get("n_imaginary"),
        "n_unresolved_vibrational_modes": report.get(
            "n_unresolved_vibrational_modes"),
    }


def _dump(path: Path, record: dict) -> None:
    path.write_text(json.dumps(record, indent=2) + "\n")


def fresh_cell_directory(dest: Path) -> None:
    """An empty case directory; files of an earlier attempt are kept aside.

    Snakemake removes only the declared run.json before rerunning a cell, so
    files left by an earlier attempt would otherwise mix with the new run.
    The earlier attempt moves to .attempts/<label>-<time>.
    """
    if dest.exists() and any(dest.iterdir()):
        attempts = dest.parent / ".attempts"
        attempts.mkdir(exist_ok=True)
        dest.rename(attempts / f"{dest.name}-{time.strftime('%Y%m%dT%H%M%S')}")
    dest.mkdir(parents=True, exist_ok=True)


def execute_task(task: dict, root: Path, cfg: dict, timeout: float) -> dict:
    pipeline_start = time.monotonic()
    pin_source_root(cfg)
    pin_validator_path(cfg)
    metric = cfg["numerics"].get("convergence_metric", CONVERGENCE_METRIC)
    if metric != CONVERGENCE_METRIC:
        raise ValueError(f"the matched eOn INI requires {CONVERGENCE_METRIC}, got {metric}")
    cfg = dict(cfg, numerics=dict(cfg["numerics"], convergence_metric=metric))
    dest = root / task["set"] / task["method"] / task["label"]
    fresh_cell_directory(dest)
    client = cfg["eon_client"]
    record = {
        "set": task["set"],
        "label": task["label"],
        "method": task["method"],
        "charge": task["charge"],
        "spin": task["spin"],
        "model": task["model"],
        "eonclient": client["eonclient"],
        "engine_path": client["engine_path"],
        "eon_source_revision": client["source_revision"],
        "oci_trigger": client["oci_trigger"],
    }
    try:
        version = subprocess.run(
            [client["eonclient"], "--version"], capture_output=True, text=True,
            env=_library_env(list(client["lib_dirs"])), timeout=60,
        )
        record["eonclient_version"] = (version.stdout or version.stderr).strip()
    except (OSError, subprocess.TimeoutExpired) as error:
        record["eonclient_version"] = f"unavailable: {error}"

    try:
        record["seed_preparation"] = write_cell_inputs(
            task, dest, cfg["numerics"], client["engine_path"],
            retained_root=(cfg.get("birkholz") or {}).get("retained_root"))
    except (OSError, ValueError) as error:
        record.update({
            "phase": "stage",
            "ok": False,
            "reason": str(error),
            "calls": phase_calls(None),
            "validation_calls": None,
            "matched_success": False,
        })
        _dump(dest / "run.json", record)
        return record

    search = run_client(
        dest, client["eonclient"], list(client["lib_dirs"]), timeout,
        launcher=client.get("launcher", []), threads=client.get("threads"),
    )
    record["search"] = search
    record["calls"] = search["calls"]
    if task["method"] in NEB_METHODS:
        record["banner_matches"] = banner_matches(task["method"], search["banner"])
    geometry = candidate_geometry(dest, task["method"])
    validation = None
    if geometry is None:
        record["validation_calls"] = None
        record["validation_reason"] = "no candidate geometry"
    else:
        try:
            validation = run_validation(dest, geometry, task, cfg)
        except subprocess.TimeoutExpired:
            validation = {"rc": None, "timed_out": True, "calls": None, "report": None}
        except (OSError, json.JSONDecodeError, KeyError, ValueError,
                TimeoutError, RuntimeError) as error:
            validation = {"rc": None, "calls": None, "report": None,
                          "reason": str(error)}
        record["validation"] = {
            key: validation[key] for key in validation if key != "report"
        }
        if validation.get("report") is not None:
            for key in ("n_imaginary", "n_unresolved_vibrational_modes",
                        "max_force_eV_per_A", "force_l2_eV_per_A", "energy_eV",
                        "n_imaginary_above_frequency_tolerance"):
                record["validation"][key] = validation["report"].get(key)
            record["validation"]["index_refinement"] = (
                validation["report"].get("index_refinement"))
        record["validation_calls"] = validation.get("calls")
        record["refinement_calls"] = validation.get("refinement_calls")
    record["acceptance"] = matched_success(task, search, validation, cfg["numerics"])
    record["optimizer_stop"] = record["acceptance"]["optimizer_stop"]
    calls = search["calls"]
    record["total_oracle_calls"] = total_oracle_calls(
        calls["total"], record.get("seed_preparation"), record["validation_calls"],
    )
    record["ok"] = record["acceptance"]["matched_success"]
    record["pipeline_wall_s"] = time.monotonic() - pipeline_start
    record["source_sha256"] = {}
    inputs = [Path(client["eonclient"]), Path(client["engine_path"]), Path(task["model"]),
              dest / "config.ini", dest / "reactant.con", dest / "product.con"]
    for source in inputs:
        with source.open("rb") as stream:
            record["source_sha256"][str(source)] = hashlib.file_digest(stream, "sha256").hexdigest()
    _dump(dest / "run.json", record)
    return record


def write_tasks(cfg: dict, path: Path, **filters) -> list[dict]:
    rows = task_rows(cfg, **filters)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(rows, indent=2) + "\n")
    return rows


def _install_term_dump(dest_holder: dict):
    def handler(signum, frame):
        dest = dest_holder.get("path")
        if dest is not None:
            record = {
                "phase": "signal",
                "signal": signum,
                "calls": phase_calls(None),
                "validation_calls": None,
                "matched_success": False,
                "reason": "terminated before the record was written",
            }
            results = dest / "results.dat"
            if results.is_file():
                record["calls"] = phase_calls(parse_results_dat(results.read_text()))
            try:
                _dump(dest / "run.json", record)
            except OSError:
                pass
        raise SystemExit(128 + signum)

    signal.signal(signal.SIGTERM, handler)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    plan = sub.add_parser("plan")
    plan.add_argument("--config", type=Path, required=True)
    plan.add_argument("--tasks", type=Path, required=True)
    plan.add_argument("--set", dest="only_set", choices=("baker", "birkholz"))
    plan.add_argument("--label")
    plan.add_argument("--method")

    execute = sub.add_parser("execute")
    execute.add_argument("--config", type=Path, required=True)
    execute.add_argument("--tasks", type=Path, required=True)
    execute.add_argument("--root", type=Path, required=True)
    execute.add_argument("--index", type=int, required=True)
    execute.add_argument("--timeout", type=float, default=None)

    args = parser.parse_args(argv)
    cfg = load_config(args.config)
    if args.command == "plan":
        if cfg.get("runtime"):
            sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "scripts"))
            from runtime_cli import verify_runtime
            runtime = verify_runtime(
                Path(cfg["native_build"]), Path(cfg["runtime"]["prefix"]),
                cfg["runtime"]["archive_sha256"],
            )
            if runtime["source_revision"] != cfg["runtime"]["source_revision"]:
                raise ValueError("validator runtime source differs from the profile")
            client = cfg["eon_client"]
            with Path(client["eonclient"]).open("rb") as stream:
                checksum = hashlib.file_digest(stream, "sha256").hexdigest()
            if checksum != client["eonclient_sha256"]:
                raise ValueError("eOn client checksum differs from the profile")
            print(json.dumps({"runtime": runtime, "eonclient_sha256": checksum}))
        rows = write_tasks(
            cfg, args.tasks, only_set=args.only_set, only_label=args.label,
            only_method=args.method,
        )
        print(f"tasks={len(rows)} file={args.tasks}")
        return 0

    rows = json.loads(args.tasks.read_text())
    if args.index < 0 or args.index >= len(rows):
        raise SystemExit(f"index {args.index} outside 0..{len(rows) - 1}")
    task = rows[args.index]
    dest_holder: dict = {}
    _install_term_dump(dest_holder)
    dest_holder["path"] = (
        args.root / task["set"] / task["method"] / task["label"]
    )
    timeout = args.timeout
    if timeout is None:
        timeout = float(cfg["resources"]["wall_s"]) - 600.0
    record = execute_task(task, args.root, cfg, timeout)
    print(json.dumps({
        "set": record["set"], "label": record["label"],
        "method": record["method"], "ok": record.get("ok"),
        "calls": record.get("calls"),
        "validation_calls": record.get("validation_calls"),
        "matched_success": record.get("acceptance", {}).get("matched_success"),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
