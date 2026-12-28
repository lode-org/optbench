"""Launch one recorded campaign cell from its OptBench template.

The template states the campaign's recorded protocol. The cell file
names the inputs of one cell and the interpreter of that campaign. The
driver is the copy OptBench keeps under vendor/. A cell that states
timeout_s is stopped at that number. Otherwise OptBench holds the
template wall plus its margin. It reads the force calls the driver
finished and writes benchmark.dat, benchmark.starts.jsonl and
benchmark.v2.json. The campaign's own output stays where the driver
wrote it.
"""

from __future__ import annotations

import json
import math
import os
import shutil
import sys
import time
from pathlib import Path

from optbench.campaign import load_template, resolve_problem
from optbench.engines.common import registry_pin, require_pin, write_campaign
from optbench.engines.molecular.subprocess_budget import THREAD_NAMES, run_bounded

VENDOR = Path(__file__).resolve().parent / "vendor"
_SUCCESS_KEYS = (
    "accepted",
    "certificate_pass",
    "converged",
    "ok",
    "passed",
    "success",
    "solved",
)
RESULT_KEYS = ("force_calls", "max_force")


def _toml_text(value) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def protocol_of(template: dict) -> dict:
    """The recorded protocol. Every shared key is required."""
    block = template.get("recorded")
    if not isinstance(block, dict):
        raise ValueError(f"{template['id']} needs a recorded table")
    required = (
        "campaign",
        "driver",
        "wall_s",
        "wall_margin_s",
        "force_stop_eV_A",
        "force_norm",
        "threads",
        "pin_threads",
        "seeds",
        "start_displacement_A",
        "potential",
        "model",
        "task",
    )
    missing = [name for name in required if name not in block]
    if missing:
        raise ValueError(f"{template['id']} recorded table lacks {', '.join(missing)}")
    driver = VENDOR / str(block["driver"])
    if not driver.is_file():
        raise FileNotFoundError(f"{template['id']} driver {block['driver']} is not in OptBench")
    return dict(block)


def result_fields(template: dict) -> dict[str, list[str]]:
    """Where the driver's output states a count and a force. Dots enter a table.

    An empty list means the driver does not state the value. A field of the
    output that holds the requested tolerance is never a measured force.
    """
    table = (template.get("recorded") or {}).get("result")
    if not isinstance(table, dict) or sorted(table) != sorted(RESULT_KEYS):
        raise ValueError(f"{template['id']} recorded.result needs {', '.join(RESULT_KEYS)}")
    return {key: [str(path) for path in table[key]] for key in RESULT_KEYS}


def _overlay(source: Path, target: Path) -> None:
    """Put OptBench's vendor files at target without writing through links."""
    if target.is_symlink() or target.is_file():
        origin = target.resolve() if target.is_symlink() else None
        target.unlink()
        target.mkdir(parents=True)
        if origin is not None and origin.is_dir():
            for child in origin.iterdir():
                os.symlink(child, target / child.name)
    elif not target.exists():
        target.mkdir(parents=True)
    for child in sorted(source.iterdir()):
        dest = target / child.name
        if child.is_dir():
            _overlay(child, dest)
        else:
            if dest.is_symlink() or dest.exists():
                dest.unlink()
            shutil.copy2(child, dest)


def launch_root(work: Path, campaign_root: Path | None) -> Path:
    """A tree whose drivers are OptBench's and whose data is the campaign's."""
    root = work / "launch-root"
    if root.exists():
        shutil.rmtree(root)
    root.mkdir(parents=True)
    if campaign_root is not None and campaign_root.is_dir():
        for child in sorted(campaign_root.iterdir()):
            if child.name == ".git":
                continue
            os.symlink(child.resolve(), root / child.name)
    _overlay(VENDOR, root)
    return root


def _flag_of(token: str) -> str | None:
    if not token.startswith("--"):
        return None
    return token.split("=", 1)[0]


def driver_argv(block: dict, cell: dict) -> list[str]:
    """The driver arguments: the cell's, then every recorded option it left out."""
    given = [str(item) for item in cell.get("argv") or []]
    present = {flag for flag in (_flag_of(item) for item in given) if flag}
    argv = [str(item) for item in block.get("subcommand") or [] if str(item) not in present]
    argv.extend(given)
    defaults = block.get("options") or {}
    for flag, value in defaults.items():
        if not str(flag).startswith("--"):
            raise ValueError(f"recorded option {flag} is not a flag")
        if flag in present:
            continue
        argv.extend([str(flag), _toml_text(value)])
    return argv


def stated_number(record: dict, paths: list[str]) -> float | None:
    """The first finite number the output holds at one of the paths."""
    for path in paths:
        node = record
        for key in path.split("."):
            node = node.get(key) if isinstance(node, dict) else None
        if isinstance(node, (int, float)) and not isinstance(node, bool) and math.isfinite(node):
            return node
    return None


def stated_text(record: dict, paths: list[str]) -> str | None:
    """The first text the output holds at one of the paths."""
    for path in paths:
        node = record
        for key in path.split("."):
            node = node.get(key) if isinstance(node, dict) else None
        if isinstance(node, str) and node:
            return node
    return None


def native_record(path: Path | None) -> dict:
    if path is None or not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    return data if isinstance(data, dict) else {}


def force_calls(record: dict, paths: list[str], work: Path) -> int | None:
    """Calls the driver finished, or None when it states none."""
    value = stated_number(record, paths)
    if value is not None:
        return int(value)
    for name in ("optbench-calls.ledger", "oracle_calls.txt", "search_calls.txt"):
        ledger = work / name
        if ledger.is_file():
            lines = ledger.read_text(encoding="utf-8", errors="replace").split()
            if lines:
                try:
                    return int(float(lines[-1]))
                except ValueError:
                    continue
    return None


def succeeded(record: dict, code: int | None) -> bool:
    for key in _SUCCESS_KEYS:
        if key in record and isinstance(record[key], bool):
            return bool(record[key])
    return code == 0 and bool(record)


def _child_env(block: dict, cell: dict, root: Path) -> dict[str, str]:
    env = dict(os.environ)
    for name, value in (cell.get("environment") or {}).items():
        env[str(name)] = str(value)
    if bool(block["pin_threads"]):
        threads = str(int(block["threads"]))
        for name in THREAD_NAMES:
            env[name] = threads
    env["OPTBENCH_RECORDED_ROOT"] = str(root)
    for name, value in (block.get("environment") or {}).items():
        env[str(name)] = _toml_text(value)
    return env


def _budget(spec: dict, block: dict) -> tuple[float, int | float]:
    """Return the wall named in the record and the seconds the child may run.

    A cell that states timeout_s is stopped at that number. Otherwise the
    template wall plus its margin is the budget, and the record names the
    template wall.
    """
    if "timeout_s" not in spec:
        wall = float(block["wall_s"])
        return wall, int(wall + float(block["wall_margin_s"]))
    raw = spec["timeout_s"]
    if isinstance(raw, bool) or not isinstance(raw, (int, float)):
        raise ValueError("recorded timeout must be a number")
    stated = float(raw)
    if not math.isfinite(stated) or stated <= 0:
        raise ValueError("recorded timeout must be finite and positive")
    return stated, stated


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
    cell: Path | None = None,
    engine: str | None = None,
) -> dict:
    if int(workers) != 1:
        raise ValueError("a recorded campaign cell runs alone; workers must be 1")
    if cell is None:
        raise ValueError("a recorded campaign needs --cell with the inputs of one cell")
    root = Path(root)
    problem = resolve_problem(root, problem_name)
    template = load_template(root, template_name)
    if engine is not None and template["engine"] != engine:
        raise ValueError(f"{template_name} is not the {engine} engine")
    allowed = [str(item) for item in template.get("problems") or [template.get("problem")]]
    if problem["id"] not in allowed:
        raise ValueError(f"{template_name} belongs to {', '.join(allowed)}")
    pin = registry_pin(root, str(template["code"]))
    require_pin(template, pin)
    block = protocol_of(template)
    fields = result_fields(template)
    spec = json.loads(Path(cell).read_text(encoding="utf-8"))
    if str(spec.get("campaign")) != str(block["campaign"]):
        raise ValueError(f"{cell} is the {spec.get('campaign')} campaign, not {block['campaign']}")
    output = Path(output)
    native = Path(spec["native_output"]) if spec.get("native_output") else None
    if native is not None and native.resolve() == output.resolve():
        raise ValueError("the OptBench output cannot be the campaign's own output")
    base = Path(work) if work is not None else output.parent / (output.stem + "-work")
    base.mkdir(parents=True, exist_ok=True)
    campaign_root = Path(spec["campaign_root"]) if spec.get("campaign_root") else None
    tree = launch_root(base, campaign_root)
    interpreter = [str(item) for item in spec.get("interpreter") or [sys.executable]]
    driver = tree / str(block["driver"])
    argv = [*interpreter, str(driver), *driver_argv(block, spec)]
    cwd = Path(spec.get("cwd") or os.getcwd())
    wall, budget = _budget(spec, block)
    label = str(reaction if reaction is not None else spec.get("reaction") or "cell")
    value = int(seed if seed is not None else spec.get("seed") or 0)
    seeds = [int(item) for item in block["seeds"]]
    if seeds and value not in seeds and bool(block.get("strict_seeds", False)):
        raise ValueError(f"seed {value} is not one of {seeds}")
    started = time.monotonic()
    code, stdout, stderr, timed_out = run_bounded(
        argv, cwd, _child_env(block, spec, tree), budget
    )
    elapsed = time.monotonic() - started
    sys.stdout.write(stdout)
    sys.stderr.write(stderr)
    (base / "child.log").write_text(stdout + stderr, encoding="utf-8")
    if native is not None and bool(block.get("prints_record", False)):
        native.parent.mkdir(parents=True, exist_ok=True)
        native.write_text(stdout, encoding="utf-8")
    record = native_record(native)
    calls = force_calls(record, fields["force_calls"], base)
    # A cell can name another build than the one the campaign recorded.
    revision = stated_text(record, [str(path) for path in block.get("revision") or []])
    revision = revision or stated_text(spec, ["revision"])
    ok = (not timed_out) and succeeded(record, code)
    if ok:
        failure = None
    elif timed_out:
        failure = "wall"
    elif not record:
        failure = "crash"
    else:
        failure = "wrong_stationary"
    start = {
        "schema": "optbench.start/v2",
        "start": f"{label}-seed-{value}",
        "reaction": label,
        "panel": problem["id"],
        "seed": value,
        "force_calls": calls,
        "force_calls_stated": calls is not None,
        "verify_calls": 0,
        "counter": "harness",
        "comparable": bool(template.get("comparable", False)),
        "success": ok,
        "failure": failure,
        "reasons": [] if failure is None else [failure],
        "force_norm": stated_number(record, fields["max_force"]),
        "hessian_index": None,
        "expected_index": 1,
        "converged": ok,
        "wall_s": round(elapsed, 6),
        "stop_reason": (
            "child exceeded the OptBench budget" if timed_out else f"child exited {code}"
        ),
        "library": template["code"],
        "native_output": str(native) if native is not None else None,
    }
    cap = int((problem.get("convergence") or {}).get("max_force_calls", 10000))
    summary = write_campaign(
        output,
        [start],
        template,
        problem,
        {"cap": cap},
        {
            "campaign": block["campaign"],
            "driver": block["driver"],
            "argv": argv,
            "wall_s": wall,
            "force_stop_eV_A": block["force_stop_eV_A"],
            "force_norm": block["force_norm"],
            "threads": block["threads"],
            "seeds": seeds,
            "start_displacement_A": block["start_displacement_A"],
            "potential": block["potential"],
            "model": block["model"],
            "task": block["task"],
            "native_output": str(native) if native is not None else None,
            "native_revision": revision,
        },
        images=None,
        comment=(
            f"Recorded {block['campaign']} on {problem['id']}. "
            f"Wall {wall:g} s. Force stop {block['force_stop_eV_A']} eV/A."
            + ("" if calls is not None else " The driver states no force-call count.")
            + ("" if revision is None else f" The native build is revision {revision}.")
        ),
        counter="harness",
    )
    if timed_out:
        raise SystemExit(124)
    if code not in (0, None):
        raise SystemExit(int(code))
    return summary
