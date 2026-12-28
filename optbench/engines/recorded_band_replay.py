"""Launch one recorded band replay.

The cell carries the recorded gprn command, the stated outer-step
limit and the timeout. OptBench starts gprn, holds that timeout,
counts the oracle calls and writes benchmark.dat,
benchmark.starts.jsonl and benchmark.v2.json. The recorded replay
script is not started.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import time
from pathlib import Path

from optbench.campaign import load_template, resolve_problem
from optbench.engines.common import registry_pin, require_pin, write_campaign
from optbench.engines.molecular.native_band import oracle_calls
from optbench.engines.molecular.subprocess_budget import run_bounded
from optbench.engines.recorded.campaign import protocol_of

ENGINE = "recorded-band-replay"

_DRIVER_THREADS = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "FLEXIBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "KOKKOS_NUM_THREADS",
)


def available() -> str | None:
    """None: the cell names the gprn binary to launch."""
    return None


def _digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _flag_values(argv: list[str], flag: str) -> list[str]:
    found: list[str] = []
    index = 0
    while index < len(argv):
        item = argv[index]
        if item == flag:
            if index + 1 >= len(argv):
                raise ValueError(f"{flag} needs a value")
            found.append(argv[index + 1])
            index += 2
            continue
        if item.startswith(flag + "="):
            found.append(item.split("=", 1)[1])
        index += 1
    return found


def _command(spec: dict) -> list[str]:
    argv = [str(item) for item in spec.get("argv") or []]
    if not argv or Path(argv[0]).name != "gprn":
        raise ValueError("a band replay launches gprn")
    return argv


def _outer_limit(spec: dict, argv: list[str]) -> int:
    if "outer_iterations" not in spec:
        raise ValueError("a band replay states outer_iterations")
    limit = spec["outer_iterations"]
    if isinstance(limit, bool) or not isinstance(limit, int) or limit < 1:
        raise ValueError("outer iterations must be a positive integer")
    if _flag_values(argv, "--max-iterations") != [str(limit)]:
        raise ValueError("the command outer-step limit is not the stated limit")
    return limit


def _budget(spec: dict, wall_s: float) -> int:
    raw = spec["timeout_s"] if "timeout_s" in spec else wall_s
    if isinstance(raw, bool) or not isinstance(raw, (int, float)):
        raise ValueError("band replay timeout must be a number")
    value = float(raw)
    if not math.isfinite(value) or value <= 0:
        raise ValueError("band replay timeout must be finite and positive")
    return max(1, math.ceil(value))


def _environment(output: Path) -> dict[str, str]:
    """The launch environment.

    GPR_DRIVER_THREADS, when the replay set it, is the same BLAS and
    OpenMP assignment the recorded launcher applied. Other thread
    choices stay on the recorded command.
    """
    env = dict(os.environ)
    env["GPR_TRAINING_AUDIT"] = str(output / "training-audit.txt")
    threads = env.get("GPR_DRIVER_THREADS")
    if threads:
        for name in _DRIVER_THREADS:
            env[name] = threads
    return env


def _unchanged(hashes: dict) -> bool:
    if not hashes:
        return True
    for name, expected in hashes.items():
        try:
            found = _digest(Path(str(name)))
        except OSError:
            return False
        if found != str(expected):
            return False
    return True


def _program_hash(path: Path) -> str | None:
    try:
        return _digest(path)
    except OSError:
        return None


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
) -> dict:
    del limit
    if int(workers) != 1:
        raise ValueError("a band replay runs alone; workers must be 1")
    if cell is None:
        raise ValueError("a band replay needs --cell with the recorded command")
    root = Path(root)
    problem = resolve_problem(root, problem_name)
    template = load_template(root, template_name)
    if template["engine"] != ENGINE:
        raise ValueError(f"{template_name} is not the {ENGINE} engine")
    allowed = [str(item) for item in template.get("problems") or [template.get("problem")]]
    if problem["id"] not in allowed:
        raise ValueError(f"{template_name} belongs to {', '.join(allowed)}")
    require_pin(template, registry_pin(root, str(template["code"])))
    # The recorded table names the campaign and the default timeout.
    # It does not name a program OptBench starts.
    block = protocol_of(template)
    spec = json.loads(Path(cell).read_text(encoding="utf-8"))
    if str(spec.get("campaign")) != str(block["campaign"]):
        raise ValueError(f"{cell} is the {spec.get('campaign')} campaign, not {block['campaign']}")
    argv = _command(spec)
    outer = _outer_limit(spec, argv)
    seconds = _budget(spec, float(block["wall_s"]))
    destination = Path(spec["native_output"])
    if destination.exists() and not destination.is_dir():
        raise ValueError("band replay output must be a directory")
    destination.mkdir(parents=True, exist_ok=True)
    cwd = Path(spec.get("cwd") or destination)
    if work is not None:
        Path(work).mkdir(parents=True, exist_ok=True)
    (destination / "gprn.argv.json").write_text(
        json.dumps(argv, indent=2) + "\n",
        encoding="utf-8",
    )
    label = str(reaction if reaction is not None else spec.get("reaction") or "band")
    value = int(seed if seed is not None else spec.get("seed") or 0)
    started = time.monotonic()
    try:
        code, stdout, stderr, timed_out = run_bounded(
            argv, cwd, _environment(destination), seconds
        )
    except OSError as error:
        code, stdout, stderr, timed_out = 127, "", f"{error}\n", False
    elapsed = time.monotonic() - started
    (destination / "gprn.log").write_text(stdout + stderr, encoding="utf-8")
    counted = oracle_calls(stdout + stderr, "gprn")
    history = (destination / "history.con").is_file() and (destination / "band.h5").is_file()
    unchanged = _unchanged(spec.get("input_sha256") or {})
    recorded_code = 124 if timed_out else int(code if code is not None else 1)
    # gprn exits with 2 for a band that did not converge. That replay is complete.
    complete = (not timed_out) and recorded_code in (0, 2) and history and unchanged
    ok = complete and recorded_code == 0
    if ok:
        failure = None
        stop = "band replay finished"
    elif complete:
        failure = "wrong_stationary"
        stop = "gprn exited 2, the band is not converged"
    elif timed_out:
        failure = "wall"
        stop = "child exceeded the OptBench budget"
    elif not history:
        failure = "crash"
        stop = "band replay wrote no history"
    elif not unchanged:
        failure = "crash"
        stop = "a recorded input changed"
    else:
        failure = "crash"
        stop = f"child exited {recorded_code}"
    output = Path(output)
    start = {
        "schema": "optbench.start/v2",
        "start": f"{label}-seed-{value}",
        "reaction": label,
        "panel": problem["id"],
        "seed": value,
        # A missing oracle line is not zero calls. The count stays unstated.
        "force_calls": None if counted is None else int(counted),
        "force_calls_stated": counted is not None,
        "verify_calls": 0,
        "counter": "harness",
        "comparable": bool(template.get("comparable", False)),
        "success": ok,
        "failure": failure,
        "reasons": [] if failure is None else [failure],
        "force_norm": None,
        "hessian_index": None,
        "expected_index": 1,
        "converged": ok,
        "wall_s": round(elapsed, 6),
        "returncode": recorded_code,
        "history_written": history,
        "source_unchanged": unchanged,
        "outer_iterations": outer,
        "stop_reason": stop,
        "library": template["code"],
        "native_output": str(destination),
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
            "outer_iterations": outer,
            "timeout_s": seconds,
            "argv": argv,
            "program_sha256": _program_hash(Path(argv[0])),
            "native_output": str(destination),
        },
        images=None,
        comment=(
            f"Recorded band replay on {problem['id']}. "
            f"Outer steps {outer}. Timeout {seconds} s."
        ),
        counter="harness",
    )
    if timed_out:
        raise SystemExit(124)
    if recorded_code not in (0, 2):
        raise SystemExit(recorded_code)
    if not history or not unchanged:
        raise SystemExit(1)
    return summary
