"""OptBench launch, budget, force counter and result files for molecular arms."""

from __future__ import annotations

import json
import os
import sys
import time
from importlib import metadata
from pathlib import Path

from optbench.campaign import load_template, resolve_problem
from optbench.engines.common import registry_pin, require_pin, write_campaign
from optbench.engines.molecular.inputs import reactions, uma_package
from optbench.engines.molecular.protocol import (
    FMAX_EV_A,
    LEDGER_ENV,
    SEEDS,
    START_DISPLACEMENT_A,
    WALL_S,
)
from optbench.engines.molecular.subprocess_budget import run_bounded, thread_env

ARMS = (
    "gpridge",
    "catlearn",
    "optim",
    "eon_neb",
    "eon_dimer",
    "sella",
    "ase_dimer",
    "pysis_prfo",
    "pysis_dimer",
    "geometric_ts",
    "geometric_neb",
)
# The index-one Hessian runs after the search wall. This margin covers it.
VALIDATION_S = 300
_NATIVE_LEDGERS = ("oracle_calls.txt", "search_calls.txt")


def protocol_of(template: dict, problem: dict) -> dict:
    """The molecular protocol the template states. Every value is required."""
    block = template.get("molecular")
    if not isinstance(block, dict):
        raise ValueError(f"{template['id']} needs a molecular table")
    required = (
        "arm",
        "wall_s",
        "force_stop_eV_A",
        "force_norm",
        "threads",
        "seeds",
        "start_displacement_A",
        "potential",
        "model",
        "task",
    )
    missing = [name for name in required if name not in block]
    if missing:
        raise ValueError(f"{template['id']} molecular table lacks {', '.join(missing)}")
    if block["arm"] not in ARMS:
        raise ValueError(f"{template['id']} arm {block['arm']} is unknown")
    if float(block["wall_s"]) != float(WALL_S):
        raise ValueError(f"{template['id']} wall_s must be {WALL_S}")
    if abs(float(block["force_stop_eV_A"]) - FMAX_EV_A) > 1e-12:
        raise ValueError(f"{template['id']} force_stop_eV_A must be {FMAX_EV_A}")
    if block["force_norm"] != "max_force_on_atom":
        raise ValueError(f"{template['id']} force_norm must be max_force_on_atom")
    if int(block["threads"]) != 1:
        raise ValueError(f"{template['id']} threads must be 1")
    seeds = [int(seed) for seed in block["seeds"]]
    if seeds != list(SEEDS):
        raise ValueError(f"{template['id']} seeds must be {list(SEEDS)}")
    if abs(float(block["start_displacement_A"]) - START_DISPLACEMENT_A) > 1e-12:
        raise ValueError(f"{template['id']} start_displacement_A must be {START_DISPLACEMENT_A}")
    convergence = problem.get("convergence") or {}
    if convergence.get("norm") != "max_force_on_atom":
        raise ValueError(f"{problem['id']} convergence norm is not max_force_on_atom")
    if abs(float(convergence.get("force_norm", -1.0)) - FMAX_EV_A) > 1e-12:
        raise ValueError(f"{problem['id']} force stop is not {FMAX_EV_A}")
    return dict(block)


def _ledger(path: Path) -> int | None:
    if not path.is_file():
        return None
    text = path.read_text(encoding="utf-8", errors="replace").strip()
    if not text:
        return None
    last = text.splitlines()[-1].strip()
    try:
        return int(float(last))
    except ValueError:
        return None


def completed_calls(work: Path, arm: str) -> int:
    """Calls a finished or crashed child completed. Nothing is evaluated again."""
    counts = []
    harness = _ledger(work / "optbench-calls.ledger")
    if harness is not None:
        counts.append(harness)
    for name in _NATIVE_LEDGERS:
        value = _ledger(work / name)
        if value is not None:
            counts.append(value)
    if arm == "gpridge":
        from optbench.engines.molecular.native_band import oracle_calls

        total = 0
        seen = False
        for log, program in (("gprn.out", "gprn"), ("gprn.log", "gprn"), ("child.log", "gprn")):
            path = work / log
            if path.is_file():
                value = oracle_calls(path.read_text(encoding="utf-8", errors="replace"), program)
                if value is not None:
                    total = max(total, int(value))
                    seen = True
        dimer = work / "saddle"
        if dimer.is_dir():
            for path in sorted(dimer.glob("*.log")):
                value = oracle_calls(path.read_text(encoding="utf-8", errors="replace"), "gprd")
                if value is not None:
                    total += int(value)
                    seen = True
                    break
        if seen:
            counts.append(total)
    if arm in {"eon_neb", "eon_dimer"}:
        from optbench.engines.molecular.eon_config import phase_calls, read_results

        value = phase_calls(read_results(work / "results.dat"))["calls"]
        if value is not None:
            counts.append(int(value))
    return max(counts) if counts else 0


def _failure(row: dict) -> str | None:
    if row.get("accepted"):
        return None
    reason = str(row.get("stop_reason") or "")
    if "TimeoutError" in reason or "wall" in reason.lower():
        return "wall"
    if row.get("fmax_eV_A") is None:
        return "crash"
    return "wrong_stationary"


def start_record(name: str, reaction: dict, seed: int, row: dict, calls: int) -> dict:
    failure = _failure(row)
    return {
        "schema": "optbench.start/v2",
        "start": name,
        "reaction": reaction["label"],
        "panel": reaction["panel"],
        "seed": int(seed),
        "force_calls": int(calls),
        "verify_calls": int(row.get("validation_calls") or 0),
        "counter": "harness",
        "comparable": True,
        "success": failure is None,
        "failure": failure,
        "reasons": [] if failure is None else [failure],
        "force_norm": row.get("fmax_eV_A"),
        "hessian_index": row.get("n_imaginary"),
        "expected_index": 1,
        "converged": bool(row.get("optimizer_stopped")),
        "wall_s": row.get("wall_s"),
        "stop_reason": row.get("stop_reason"),
        "library": row.get("library"),
    }


def crash_record(
    name: str, reaction: dict, seed: int, calls: int, wall: float, reason: str
) -> dict:
    """A crashed child keeps the calls it completed and is not rescored."""
    return {
        "schema": "optbench.start/v2",
        "start": name,
        "reaction": reaction["label"],
        "panel": reaction["panel"],
        "seed": int(seed),
        "force_calls": int(calls),
        "verify_calls": 0,
        "counter": "harness",
        "comparable": True,
        "success": False,
        "failure": "crash",
        "reasons": ["crash"],
        "force_norm": None,
        "hessian_index": None,
        "expected_index": 1,
        "converged": False,
        "wall_s": round(float(wall), 6),
        "stop_reason": reason,
        "library": None,
    }


def child_env(work: Path) -> dict[str, str]:
    env = thread_env()
    env[LEDGER_ENV] = str((work / "optbench-calls.ledger").resolve())
    root = str(Path(__file__).resolve().parents[3])
    previous = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = root if not previous else root + os.pathsep + previous
    env["CUDA_VISIBLE_DEVICES"] = ""
    return env


def run_cell(job: dict) -> dict:
    """Launch one cell in a child and read back what the child completed."""
    work = Path(job["work"])
    work.mkdir(parents=True, exist_ok=True)
    for stale in ("row.json", "optbench-calls.ledger", "child.log"):
        (work / stale).unlink(missing_ok=True)
    spec = work / "job.json"
    spec.write_text(json.dumps(job, indent=2) + "\n", encoding="utf-8")
    started = time.monotonic()
    code, stdout, stderr, timed_out = run_bounded(
        [sys.executable, "-m", "optbench.engines.molecular.cell", str(spec)],
        work,
        child_env(work),
        int(WALL_S) + int(VALIDATION_S),
    )
    wall = time.monotonic() - started
    (work / "child.log").write_text(stdout + stderr, encoding="utf-8")
    reaction = job["reaction"]
    seed = int(job["seed"])
    name = str(job["name"])
    row_path = work / "row.json"
    if timed_out or code != 0 or not row_path.is_file():
        reason = "child exceeded the OptBench budget" if timed_out else f"child exited {code}"
        calls = completed_calls(work, str(job["arm"]))
        return crash_record(name, reaction, seed, calls, wall, reason)
    row = json.loads(row_path.read_text(encoding="utf-8"))
    reported = row.get("force_calls")
    calls = int(reported) if reported is not None else completed_calls(work, str(job["arm"]))
    return start_record(name, reaction, seed, row, calls)


def select(found: list[dict], seeds: list[int], reaction: str | None, seed: int | None, limit: int):
    chosen = found
    if reaction:
        chosen = [item for item in found if item["label"] == reaction]
        if not chosen:
            raise ValueError(f"no reaction {reaction}")
    if limit > 0:
        chosen = chosen[: int(limit)]
    picked = list(seeds)
    if seed is not None:
        if int(seed) not in seeds:
            raise ValueError(f"seed {seed} is not one of {seeds}")
        picked = [int(seed)]
    return chosen, picked


def package_versions() -> dict:
    """Installed releases that enter the arithmetic of a cell.

    The eOn band of 01_hcn takes 1152 calls under NumPy 2.2.6 and 1440 under
    NumPy 2.5.4. The two releases superpose the product 2.2e-16 A apart, and
    the initial path of eOn amplifies that. Only the release tells the two
    records apart.
    """
    found = {}
    for name in ("numpy", "scipy", "ase", "torch"):
        try:
            found[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            found[name] = None
    return found


def run(
    root: Path,
    problem_name: str,
    template_name: str,
    *,
    output: Path,
    workers: int = 1,
    work: Path | None = None,
    limit: int = 0,
    reaction: str | None = None,
    seed: int | None = None,
) -> dict:
    if int(workers) != 1:
        raise ValueError("molecular campaigns run serially; workers must be 1")
    # A cell runs in its own folder, so its input paths cannot stay relative.
    root = Path(root).resolve()
    problem = resolve_problem(root, problem_name)
    template = load_template(root, template_name)
    stated = template.get("problem")
    if stated and stated != problem["id"]:
        raise ValueError(f"{template_name} belongs to {stated}")
    pin = registry_pin(root, str(template["code"]))
    require_pin(template, pin)
    block = protocol_of(template, problem)
    arm = str(block["arm"])
    from optbench.engines.molecular.availability import reason

    missing = reason(arm)
    if missing is not None:
        raise RuntimeError(f"{arm} cannot start: {missing}")
    chosen_seeds = [int(s) for s in block["seeds"]]
    found, seeds = select(reactions(root, problem), chosen_seeds, reaction, seed, limit)
    output = Path(output)
    base = Path(work) if work is not None else output.parent / (output.stem + "-work")
    records = []
    for item in found:
        package = uma_package(item)
        for value in seeds:
            name = f"{item['label']}-seed-{value}"
            job = {
                "name": name,
                "arm": arm,
                "reaction": item,
                "seed": int(value),
                "package": str(package),
                "work": str((base / item["label"] / f"seed-{value}").resolve()),
            }
            records.append(run_cell(job))
    cap = int(problem["convergence"]["max_force_calls"])
    return write_campaign(
        output,
        records,
        template,
        problem,
        {"cap": cap},
        {
            "arm": arm,
            "wall_s": WALL_S,
            "force_stop_eV_A": FMAX_EV_A,
            "force_norm": "max_force_on_atom",
            "threads": 1,
            "seeds": seeds,
            "start_displacement_A": START_DISPLACEMENT_A,
            "potential": "uma",
            "model": "uma-s-1p1",
            "task": "omol",
            "packages": package_versions(),
        },
        images=None,
        comment=(
            f"Molecular {arm} on {problem['id']}. "
            f"Wall {WALL_S} s. Force stop {FMAX_EV_A} eV/A on max_force_on_atom."
        ),
        counter="harness",
    )
