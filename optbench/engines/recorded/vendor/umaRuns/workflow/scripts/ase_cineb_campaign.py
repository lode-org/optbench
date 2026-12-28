#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Plan, run and tabulate the plain ASE climbing-image NEB comparator arm.

Two panels share the band loop and its stop (``ase_cineb_band.py``):

``baker``
    The 24 Baker-Chan reactions on the packaged UMA oracle, one reaction per
    cell (``run_ase_cineb_cell.py``). Charge, spin, endpoints and the compiled
    package come from the committed native manifest, and each input is checked
    against the hash that manifest records, so the arm reads the inputs the GP
    boards read.

``heptamer``
    The OptBench Pt(111) heptamer pairs on the energy-shifted Morse potential,
    one pair per cell (``run_ase_heptamer_cell.py``). The pairs come from the
    OptBench minima archive, identified by its SHA-256.

Each cell writes ``<root>/<panel>/ase_cineb/<label>/run.json`` in the shape
of the other comparator arms. ``table`` writes the per-cell table and its
summary; ``columns`` rewrites the Baker table in the columns of the
manuscript's data file.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tarfile
import time
from pathlib import Path

import yaml

UMARUNS = Path(__file__).resolve().parents[2]
REPO = UMARUNS.parent
SCRIPTS = Path(__file__).resolve().parent
METHOD = "ase_cineb"
PANELS = ("baker", "heptamer")
ADAPTERS = {"baker": "run_ase_cineb_cell.py", "heptamer": "run_ase_heptamer_cell.py"}
ASE_SOURCES = ("mep/neb.py", "optimize/optimize.py", "optimize/fire.py",
               "optimize/lbfgs.py")
_VARIABLE = re.compile(r"\$(?:\{(\w+)\}|(\w+))")


def _expand(value, env):
    if isinstance(value, dict):
        return {key: _expand(item, env) for key, item in value.items()}
    if isinstance(value, list):
        return [_expand(item, env) for item in value]
    if not isinstance(value, str):
        return value

    def lookup(match):
        name = match.group(1) or match.group(2)
        if name not in env:
            raise ValueError(f"the configuration names the unset variable ${name}")
        return env[name]

    return _VARIABLE.sub(lookup, value)


def load_config(path: Path) -> dict:
    """The profile with environment variables expanded.

    ``GPR_ENV_ROOT`` is the checkout whose pixi environments the campaign
    uses; it defaults to this checkout.
    """
    env = dict(os.environ)
    env.setdefault("GPR_ENV_ROOT", str(REPO))
    cfg = _expand(yaml.safe_load(Path(path).read_text()), env)
    panel = cfg.get("panel")
    if panel not in PANELS:
        raise ValueError(f"panel must be one of {PANELS}")
    return cfg


def _path(value) -> Path:
    """A configured path; a relative one is read from umaRuns."""
    path = Path(os.path.expanduser(str(value)))
    if not path.is_absolute():
        path = UMARUNS / path
    return Path(os.path.normpath(path))


def digest(path) -> str:
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def baker_tasks(cfg: dict) -> list[dict]:
    block = cfg["baker"]
    manifest = json.loads(_path(block["manifest"]).read_text())
    data = _path(block["data"])
    cells = {cell["label"]: cell for cell in manifest["cells"] if cell["set"] == "baker"}
    labels = block.get("labels") or list(cells)
    rows = []
    for label in labels:
        if label not in cells:
            raise ValueError(f"the manifest has no Baker cell {label}")
        cell = cells[label]
        endpoints = data / cell["endpoints"]
        recorded = cell["input_sha256"]
        rows.append({
            "set": "baker",
            "label": label,
            "method": METHOD,
            "charge": int(cell["charge"]),
            "spin": int(cell["spin"]),
            "task": cell["task"],
            "box_A": float(cell["box"]),
            "endpoints": str(endpoints.parent),
            "model": str(data / cell["model"]),
            "manifest": str(block["manifest"]),
            "manifest_sha256": {
                "reactant.con": recorded[cell["endpoints"] + "/reactant.con"],
                "product.con": recorded[cell["endpoints"] + "/product.con"],
                "model": recorded[cell["model"]],
            },
        })
    return rows


def heptamer_tasks(cfg: dict) -> list[dict]:
    block = cfg["heptamer"]
    archive = _path(block["archive"])
    pinned = block["archive_sha256"]
    found = digest(archive)
    if found != pinned:
        raise ValueError(f"{archive} has SHA-256 {found}, the profile pins {pinned}")
    with tarfile.open(archive) as bundle:
        names = set(bundle.getnames())
    pairs = sorted(Path(name).parent.name for name in names
                   if Path(name).name == "a.con"
                   and str(Path(name).parent / "b.con") in names)
    wanted = block.get("labels") or pairs
    rows = []
    for label in wanted:
        if label not in pairs:
            raise ValueError(f"the archive has no pair {label}")
        member = next(str(Path(name).parent) for name in names
                      if Path(name).name == "a.con" and Path(name).parent.name == label)
        rows.append({
            "set": "heptamer",
            "label": label,
            "method": METHOD,
            "archive": str(archive),
            "archive_sha256": pinned,
            "members": {"reactant.con": member + "/a.con", "product.con": member + "/b.con"},
        })
    expected = block.get("pairs")
    if expected is not None and not block.get("labels") and len(rows) != int(expected):
        raise ValueError(f"the archive holds {len(rows)} pairs, the profile expects {expected}")
    return rows


def tasks(cfg: dict) -> list[dict]:
    return baker_tasks(cfg) if cfg["panel"] == "baker" else heptamer_tasks(cfg)


def environment_record() -> dict:
    """The interpreter and the packages a cell imports, with the ASE sources hashed."""
    from importlib.metadata import PackageNotFoundError, version

    import ase

    packages = {}
    for name in ("ase", "numpy", "scipy", "torch", "readcon-chemfiles", "pyyaml"):
        try:
            packages[name] = version(name)
        except PackageNotFoundError:
            packages[name] = None
    root = Path(ase.__file__).resolve().parent
    return {
        "python": sys.version,
        "prefix": sys.prefix,
        "base_prefix": sys.base_prefix,
        "packages": packages,
        "torch_version": packages["torch"],
        "sources": {"ase": {
            "revision": packages["ase"],
            "sha256": {name: digest(root / name) for name in ASE_SOURCES},
        }},
    }


def _thread_env(threads: int) -> dict:
    env = dict(os.environ)
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS"):
        env[name] = str(threads)
    env["PYTHONPATH"] = os.pathsep.join(
        part for part in (str(SCRIPTS), str(REPO / "scripts"), env.get("PYTHONPATH", ""))
        if part)
    return env


def baker_environment(task: dict, cfg: dict) -> dict:
    """The native oracle's environment, as the other public arms set it."""
    runtime = cfg["runtime"]
    env = _thread_env(int(cfg["resources"]["cpus_per_process"]))
    libraries = [str(_path(item)) for item in runtime["lib_dirs"]]
    env["LD_LIBRARY_PATH"] = ":".join(
        part for part in (*libraries, env.get("LD_LIBRARY_PATH", "")) if part)
    env.update({
        "PATH": str(_path(runtime["prefix"]) / "bin") + os.pathsep + env.get("PATH", ""),
        "GPR_SOURCE_ROOT": str(_path(runtime["source"])),
        "GPR_SOURCE_REVISION": runtime["source_revision"],
        "GPR_NATIVE_BUILD": str(_path(runtime["build"])),
        "GPR_UMA_ENGINE": str(_path(runtime["engine"])),
        "GPR_UMA_SCHEMA": str(_path(runtime["schema"])),
        "GPR_UMA_PACKAGE": task["model"],
        "GPR_ORACLE_PYTHON_PREFIX": str(_path(runtime["prefix"])),
        "GPR_ORACLE_TORCH_VERSION": runtime["torch_version"],
    })
    return env


def baker_command(task: dict, cfg: dict, dest: Path) -> list[str]:
    runtime, num = cfg["runtime"], cfg["numerics"]
    return [str(_path(runtime["python"])), str(SCRIPTS / ADAPTERS["baker"]),
            "--label", task["label"], "--panel", task["set"],
            "--reactant", str(dest / "reactant.con"),
            "--product", str(dest / "product.con"),
            "--model", task["model"], "--charge", str(task["charge"]),
            "--spin", str(task["spin"]), "--task-name", task["task"],
            "--engine", str(_path(runtime["engine"])),
            "--schema", str(_path(runtime["schema"])),
            "--out", str(dest / "run.json"), "--work-dir", str(dest / "search"),
            "--fmax", str(num["fmax"]),
            "--interior-images", str(num["interior_images"]),
            "--spring", str(num["spring"]), "--steps", str(num["max_iterations"]),
            "--wall-s", str(cfg["resources"]["search_timeout_s"]),
            "--validation-wall-s", str(cfg["validation"]["timeout_s"])]


def heptamer_command(task: dict, cfg: dict, dest: Path) -> list[str]:
    num = cfg["numerics"]
    return [str(_path(cfg["runtime"]["python"])), str(SCRIPTS / ADAPTERS["heptamer"]),
            "--label", task["label"], "--panel", task["set"],
            "--reactant", str(dest / "reactant.con"),
            "--product", str(dest / "product.con"),
            "--out", str(dest / "run.json"), "--work-dir", str(dest / "search"),
            "--force-l2", str(num["force_l2"]),
            "--interior-images", str(num["interior_images"]),
            "--spring", str(num["spring"]), "--max-move", str(num["max_move"]),
            "--call-cap", str(num["call_cap"])]


def stage_baker(task: dict, cfg: dict, dest: Path) -> dict:
    """Check the inputs against the manifest, then write the boxed endpoints."""
    from eon_classical import stage_endpoints

    source = Path(task["endpoints"]) / task["label"]
    found = {"reactant.con": digest(source / "reactant.con"),
             "product.con": digest(source / "product.con"),
             "model": digest(task["model"])}
    if found != task["manifest_sha256"]:
        changed = sorted(name for name in found if found[name] != task["manifest_sha256"][name])
        raise ValueError(f"inputs differ from the manifest {task['manifest']}: {changed}")
    stage_endpoints(source / "reactant.con", source / "product.con", dest,
                    float(cfg["numerics"]["molecular_box_A"]))
    return {"manifest": task["manifest"], "sha256": found, "matches_manifest": True}


def stage_heptamer(task: dict, cfg: dict, dest: Path) -> dict:
    """Extract the pair from the archive whose hash the profile pins."""
    found = digest(task["archive"])
    if found != task["archive_sha256"]:
        raise ValueError(f"{task['archive']} has SHA-256 {found}")
    dest.mkdir(parents=True, exist_ok=True)
    with tarfile.open(task["archive"]) as bundle:
        for name, member in task["members"].items():
            with bundle.extractfile(member) as stream:
                (dest / name).write_bytes(stream.read())
    record = {"archive_sha256": found, "members": task["members"]}
    block = cfg["heptamer"]
    for key in ("optbench_commit", "problem"):
        if block.get(key):
            record[key] = block[key]
    return record


def execute(task: dict, root: Path, cfg: dict, environment: Path) -> dict:
    from eon_classical import _terminate_client, fresh_cell_directory

    started = time.perf_counter()
    dest = (root / task["set"] / task["method"] / task["label"]).resolve()
    result = dest / "run.json"
    if result.exists():
        raise FileExistsError(f"refusing to replace a measured cell: {result}")
    fresh_cell_directory(dest)
    installed = json.loads(Path(environment).read_text())
    if task["set"] == "baker":
        pinned = cfg["runtime"]["torch_version"]
        if installed["torch_version"] != pinned:
            raise ValueError(f"Torch {installed['torch_version']} differs from the pin {pinned}")
        if Path(installed["prefix"]).resolve() != _path(cfg["runtime"]["prefix"]).resolve():
            raise ValueError("the recorded environment is not the production Python")
        staged = stage_baker(task, cfg, dest)
        command, env = baker_command(task, cfg, dest), baker_environment(task, cfg)
        timeout = (cfg["resources"]["search_timeout_s"]
                   + cfg["validation"]["timeout_s"] + 120)
    else:
        staged = stage_heptamer(task, cfg, dest)
        command = heptamer_command(task, cfg, dest)
        env = _thread_env(int(cfg["resources"]["cpus_per_process"]))
        timeout = cfg["resources"]["search_timeout_s"]
    timed_out = False
    with (dest / "search.log").open("w") as log:
        proc = subprocess.Popen(command, cwd=dest, env=env, stdout=log,
                                stderr=subprocess.STDOUT, start_new_session=True)
        try:
            returncode = proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            timed_out = True
            _terminate_client(proc)
            returncode = proc.poll()
    if result.is_file():
        record = json.loads(result.read_text())
    else:
        record = {"label": task["label"], "panel": task["set"], "calls": None,
                  "accepted": None, "ok": False, "error": "adapter wrote no result"}
    if timed_out or returncode not in (0, 3):
        record["accepted"] = False
        record["ok"] = False
        record["error"] = record.get("error") or (
            "pipeline timeout" if timed_out else f"adapter exited {returncode}")
    record.update({
        "method": task["method"], "argv": command, "returncode": returncode,
        "pipeline_timed_out": timed_out,
        "pipeline_wall_s": time.perf_counter() - started,
        "repro_revision": os.environ.get("GPR_REPRO_REVISION"),
        "environment_sha256": digest(environment),
        "input_sha256": {name: digest(dest / name)
                         for name in ("reactant.con", "product.con")},
        "input_identity": staged,
        "source_pins": {name: value["revision"]
                        for name, value in installed["sources"].items()},
    })
    result.write_text(json.dumps(record, indent=2) + "\n")
    return record


def percentile(values, q: float) -> float:
    """Linear-interpolation percentile, the default of numpy.percentile."""
    data = sorted(float(value) for value in values)
    position = (len(data) - 1) * q / 100.0
    low, high = math.floor(position), math.ceil(position)
    return data[low] + (data[high] - data[low]) * (position - low)


def _records(root: Path, planned: list[dict]) -> list[tuple[dict, dict, Path]]:
    rows = []
    for task in planned:
        path = root / task["set"] / task["method"] / task["label"] / "run.json"
        run = json.loads(path.read_text())
        if (run.get("panel"), run.get("method"), run.get("label")) != (
                task["set"], task["method"], task["label"]):
            raise ValueError(f"{path} does not describe its planned cell")
        rows.append((task, run, path))
    return rows


def _stopped(run: dict):
    return (run.get("optimizer_stop") or {}).get("stopped")


def baker_table(records) -> tuple[list[dict], dict]:
    cells = []
    for task, run, path in records:
        accounting = run.get("call_accounting") or {}
        validation = run.get("validation") or {}
        report = run.get("native_validation") or {}
        calls = run.get("search_calls", run.get("calls"))
        cells.append({
            "set": task["set"], "method": task["method"], "label": task["label"],
            "converged": _stopped(run),
            "iterations": run.get("iterations"),
            "search_calls": calls,
            "endpoint_calls": accounting.get("endpoints"),
            "interior_calls": accounting.get("interior_images"),
            "search_wall_s": run.get("search_wall_s"),
            "climbing_image_fmax_eV_per_A": run.get("climbing_image_fmax"),
            "band_projected_fmax_eV_per_A": run.get("band_projected_fmax"),
            "stop_reason": (run.get("stop") or {}).get("kind"),
            "first_iteration_criterion_held":
                (run.get("stop") or {}).get("first_iteration_criterion_held"),
            "validated_crest_fmax_eV_per_A": validation.get("crest_fmax"),
            "validated_meets_fmax": validation.get("meets_fmax"),
            "accepted": run.get("accepted"),
            "n_imaginary": report.get("n_imaginary"),
            "validation_calls": run.get("calls_validation"),
            "max_pair_A": run.get("max_pair_A"),
            "error": run.get("error"),
            "ase_version": run.get("ase_version"),
            "repro_revision": run.get("repro_revision"),
            "run_sha256": digest(path),
        })
    return cells, _summary(cells, "climbing_image_fmax_eV_per_A")


def manuscript_columns(cells: list[dict]) -> list[dict]:
    """The Baker table in the columns the manuscript's data file has."""

    def fixed(value, digits):
        return "" if value is None else f"{value:.{digits}f}"

    return [{
        "label": row["label"],
        "calls": row["search_calls"],
        "wall_s": fixed(row["search_wall_s"], 3),
        "climb_fmax": fixed(row["climbing_image_fmax_eV_per_A"], 6),
        "force_accepted": bool(row["converged"]),
        "max_pair": fixed(row["max_pair_A"], 3),
        "status": row["error"] or "ok",
    } for row in cells]


def heptamer_table(records) -> tuple[list[dict], dict]:
    cells = []
    for task, run, path in records:
        accounting = run.get("call_accounting") or {}
        cells.append({
            "set": task["set"], "method": task["method"], "label": task["label"],
            "converged": _stopped(run),
            "iterations": run.get("iterations"),
            "search_calls": run.get("search_calls", run.get("calls")),
            "endpoint_calls": accounting.get("endpoints"),
            "interior_calls": accounting.get("interior_images"),
            "search_wall_s": run.get("search_wall_s"),
            "max_l2_eV_per_A": run.get("max_l2"),
            "climbing_image_energy_eV": run.get("climbing_image_energy_eV"),
            "stop_reason": (run.get("stop") or {}).get("kind"),
            "first_iteration_criterion_held":
                (run.get("stop") or {}).get("first_iteration_criterion_held"),
            "error": run.get("error"),
            "ase_version": run.get("ase_version"),
            "repro_revision": run.get("repro_revision"),
            "run_sha256": digest(path),
        })
    summary = _summary(cells, "max_l2_eV_per_A")
    converged = [row["search_calls"] for row in cells if row["converged"]]
    if converged:
        summary["converged_search_calls"] = {
            "median": percentile(converged, 50),
            "q25": percentile(converged, 25),
            "q75": percentile(converged, 75),
            "min": min(converged),
            "max": max(converged),
            "percentile_rule": "linear interpolation between order statistics",
        }
    return cells, summary


def _summary(cells: list[dict], force_key: str) -> dict:
    converged = [row for row in cells if row["converged"]]
    recorded = [row for row in cells if row["search_calls"] is not None]

    def total(rows, key):
        values = [row[key] for row in rows if row[key] is not None]
        return sum(values) if values else None

    return {
        "cases": len(cells),
        "converged": len(converged),
        "not_converged": [row["label"] for row in cells if not row["converged"]],
        "errors": [row["label"] for row in cells if row["error"]],
        "search_calls_recorded_cases": len(recorded),
        "search_calls_sum_all": total(recorded, "search_calls"),
        "search_calls_sum_converged": total(converged, "search_calls"),
        "search_wall_s_sum_all": total(recorded, "search_wall_s"),
        "search_wall_s_sum_converged": total(converged, "search_wall_s"),
        "largest_final_force_converged_eV_per_A": max(
            (row[force_key] for row in converged if row[force_key] is not None), default=None),
        "ase_versions": sorted({row["ase_version"] for row in cells if row["ase_version"]}),
        "counts_include": (
            "Every energy-and-force evaluation of the search, the two fixed "
            "endpoints included; evaluations of the later validation are not."
        ),
    }


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]) if rows else [])
        writer.writeheader()
        writer.writerows(rows)


def table(root: Path, planned: list[dict], cfg: dict, out: Path) -> dict:
    records = _records(root, planned)
    build = baker_table if cfg["panel"] == "baker" else heptamer_table
    cells, summary = build(records)
    summary["numerics"] = cfg["numerics"]
    out.mkdir(parents=True, exist_ok=True)
    write_csv(out / "cells.csv", cells)
    (out / "cells.json").write_text(json.dumps(cells, indent=2) + "\n")
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",
                        choices=("plan", "environment", "execute", "table", "columns"))
    parser.add_argument("--config", type=Path)
    parser.add_argument("--tasks", type=Path)
    parser.add_argument("--root", type=Path)
    parser.add_argument("--index", type=int)
    parser.add_argument("--environment", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--cells", type=Path)
    args = parser.parse_args(argv)
    if args.action == "columns":
        if args.cells is None or args.out is None:
            parser.error("columns requires --cells and --out")
        write_csv(args.out, manuscript_columns(json.loads(args.cells.read_text())))
        return 0
    if args.action == "environment":
        if args.out is None:
            parser.error("environment requires --out")
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(environment_record(), indent=2) + "\n")
        return 0
    if args.config is None or args.tasks is None:
        parser.error(f"{args.action} requires --config and --tasks")
    cfg = load_config(args.config)
    if args.action == "plan":
        args.tasks.parent.mkdir(parents=True, exist_ok=True)
        args.tasks.write_text(json.dumps(tasks(cfg), indent=2) + "\n")
        return 0
    planned = json.loads(args.tasks.read_text())
    if planned != tasks(cfg):
        raise ValueError("task plan differs from the campaign configuration")
    if args.action == "execute":
        if args.root is None or args.index is None or args.environment is None:
            parser.error("execute requires --root, --index and --environment")
        execute(planned[args.index], args.root, cfg, args.environment)
    else:
        if args.root is None or args.out is None:
            parser.error("table requires --root and --out")
        table(args.root, planned, cfg, args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
