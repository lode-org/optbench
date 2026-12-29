#!/usr/bin/env python3
"""Launch the string-method panel. One framed log per system, method, and seed."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CASES = Path(os.environ.get("H2H_CASES", "/src/panel/cases.json"))
LOGS: Path | None = None
OUT: Path | None = None
WORK: Path | None = None
PY: Path | None = None
METHODS = ("mlfsm", "fsm", "pygsm-de", "pygsm-se", "gpridge")
SEEDS = (0, 1, 2, 3, 4, 5)
OPTBENCH_SEEDS = (1, 2, 3, 4, 5, 6)


def _path(given: Path | None, name: str) -> Path:
    if given is not None:
        return given
    raw = os.environ.get(name)
    if not raw:
        raise RuntimeError(f"{name} is unset")
    return Path(raw)


def done(path: Path) -> bool:
    if not path.exists():
        return False
    try:
        row = json.loads(path.read_text())
    except json.JSONDecodeError:
        return False
    if row.get("wall_s") is None:
        return False
    # One rerun for a UMA engine fault. A second fault stays a harness fault.
    marker = Path(str(path) + ".retried")
    if row.get("harness_fault") and not marker.exists():
        marker.write_text("retried\n")
        return False
    return True


def one(job):
    logs = _path(LOGS, "H2H_LOGS")
    out_root = _path(OUT, "H2H_OUT")
    work_root = _path(WORK, "H2H_WORK")
    py = _path(PY, "H2H_PYTHON")
    case, method, seed = job
    system = case["system"]
    safe = system.replace("/", "__")
    out = out_root / method / safe / f"s{seed}.json"
    log = logs / method / safe / f"s{seed}.log"
    work = work_root / method / safe / f"s{seed}"
    if done(out):
        return system, method, seed, "skipped"
    out.parent.mkdir(parents=True, exist_ok=True)
    log.parent.mkdir(parents=True, exist_ok=True)
    work.mkdir(parents=True, exist_ok=True)
    model = Path(os.environ["MODEL_ROOT"]) / case["model"]
    env = os.environ.copy()
    env["PATH"] = "/src/capnp/bin:" + env.get("PATH", "")
    env["LD_LIBRARY_PATH"] = os.environ["H2H_LIBPATH"]
    env["OMPI_MCA_ess"] = "singleton"
    env["OMPI_MCA_btl"] = "self"
    env["RGSADDLE_LIBRARY"] = os.environ.get(
        "RGSADDLE_LIBRARY", "/src/runtime/build-native/lib/librgsaddle.so")
    env["GPR_CALC_DIR"] = "/src/gpridge-src/scripts"
    env["GPR_UMA_ENGINE"] = "/src/runtime/build-native/subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so"
    env["GPR_UMA_SCHEMA"] = "/src/gpridge-src/subprojects/rgpot/CppCore/rgpot/rpc/Potentials.capnp"
    env["MODEL_ROOT"] = "/src/payload/data"
    env["POTENTIAL_PATH"] = str(model)
    env["ENGINE_PATH"] = env["GPR_UMA_ENGINE"]
    env["TMPDIR"] = "/src/scratch"
    env["HOME"] = "/src/home"
    env["MPLCONFIGDIR"] = "/src/cache/mpl"
    env["MPLBACKEND"] = "Agg"
    threads = "1"
    env["OMP_NUM_THREADS"] = threads
    env["MKL_NUM_THREADS"] = threads
    env["OPENBLAS_NUM_THREADS"] = threads
    env["PYTHONHASHSEED"] = str(seed)
    runner = ROOT / ("optbench_gpridge.py" if method == "gpridge" else "run_one.py")
    command = [
        str(py), str(runner),
        "--cases", str(CASES),
        "--system", system,
        "--seed", str(seed),
        "--model-root", os.environ["MODEL_ROOT"],
        "--out", str(out),
        "--work", str(work),
    ]
    if method != "gpridge":
        command[6:6] = ["--method", method, "--backend", "uma"]
    # The case cap kills the process. A finished record is not relabelled.
    limit = os.environ.get("H2H_CASE_TIMEOUT", "600")
    framed = [str(ROOT / "frame.sh"), str(log), "timeout", "--signal=TERM", limit, *command]
    proc = subprocess.run(framed, env=env, cwd="/src/gpridge")
    return system, method, seed, proc.returncode


def main() -> int:
    os.environ.setdefault("MODEL_ROOT", "/src/payload/data")
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("MKL_NUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    out_root = _path(OUT, "H2H_OUT")
    cases = json.loads(CASES.read_text())
    jobs = [
        (case, method, seed)
        for case in cases
        for method in METHODS
        for seed in (OPTBENCH_SEEDS if method == "gpridge" else SEEDS)
    ]
    pending = [
        job for job in jobs
        if not done(out_root / job[1] / job[0]["system"].replace("/", "__") / f"s{job[2]}.json")
    ]
    print(f"jobs {len(jobs)} pending {len(pending)} workers 1", flush=True)
    print(f"OMP_NUM_THREADS={os.environ.get('OMP_NUM_THREADS', '')}", flush=True)
    failed = 0
    for job in pending:
        system, method, seed, status = one(job)
        print(f"{system} {method} s{seed} {status}", flush=True)
        if status not in (0, "skipped"):
            failed += 1
    print(f"finished nonzero {failed}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
