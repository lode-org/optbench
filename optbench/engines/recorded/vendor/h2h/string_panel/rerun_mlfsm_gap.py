"""Rerun the ML-FSM cells plain FSM already solves.

Writes only new files under the Hugging Face tree. Existing logs are not
opened. One cell runs at a time, with the 600 s search cap and the
certificate after it.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import campaign

ROOT = Path("/src/hf/TheochemUI/h2h-string-panel-v13")
SYSTEMS = (
    "birkholz/12_h2co",
    "baker/12_ethane_h2_abstraction",
    "birkholz/14_hydro",
)
CELLS = tuple((system, "mlfsm", seed) for system in SYSTEMS for seed in range(6))


def destinations(system: str, method: str, seed: int) -> tuple[Path, Path, Path]:
    safe = system.replace("/", "__")
    name = f"{method}-{safe}-s{seed}"
    return (
        ROOT / "results" / f"{name}.json",
        ROOT / "logs" / f"{name}.log",
        ROOT / "work" / name,
    )


def launch(system: str, method: str, seed: int) -> int:
    out, log, work = destinations(system, method, seed)
    for path in (out, log):
        if path.exists():
            print(f"refusing to overwrite {path}", flush=True)
            return 1
    if work.exists():
        print(f"refusing to reuse {work}", flush=True)
        return 1
    cases = {row["system"]: row for row in json.loads(campaign.CASES.read_text())}
    case = cases[system]
    model = Path("/src/payload/data") / case["model"]
    out.parent.mkdir(parents=True, exist_ok=True)
    log.parent.mkdir(parents=True, exist_ok=True)
    work.mkdir(parents=True)
    env = os.environ.copy()
    env.update({
        "PATH": "/src/capnp/bin:" + env.get("PATH", ""),
        "LD_LIBRARY_PATH": "/src/libs:/src/venv/lib/python3.12/site-packages/torch/lib:/src/runtime/build-native/lib",
        "OMPI_MCA_ess": "singleton",
        "OMPI_MCA_btl": "self",
        "RGSADDLE_LIBRARY": "/src/runtime/build-native/lib/librgsaddle.so",
        "GPR_CALC_DIR": "/src/gpridge-src/scripts",
        "GPR_UMA_ENGINE": "/src/runtime/build-native/subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so",
        "GPR_UMA_SCHEMA": "/src/gpridge-src/subprojects/rgpot/CppCore/rgpot/rpc/Potentials.capnp",
        "MODEL_ROOT": "/src/payload/data",
        "POTENTIAL_PATH": str(model),
        "ENGINE_PATH": "/src/runtime/build-native/subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so",
        "TMPDIR": "/src/scratch",
        "HOME": "/src/home",
        "MPLCONFIGDIR": "/src/cache/mpl",
        "MPLBACKEND": "Agg",
        "OMP_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "PYTHONHASHSEED": str(seed),
        "H2H_SEARCH_CAP": "600",
    })
    command = [
        "/src/venv/bin/python", str(HERE / "run_one.py"),
        "--cases", str(campaign.CASES),
        "--system", system,
        "--method", method,
        "--backend", "uma",
        "--seed", str(seed),
        "--model-root", "/src/payload/data",
        "--out", str(out),
        "--work", str(work),
    ]
    framed = [
        str(HERE / "frame.sh"), str(log),
        "timeout", "--signal=TERM", "4800", *command,
    ]
    print(f"start {system} {method} s{seed}", flush=True)
    proc = subprocess.run(framed, env=env, cwd=str(HERE.parents[1]))
    wall = None
    solved = None
    if out.is_file():
        row = json.loads(out.read_text())
        wall = row.get("wall_s")
        solved = row.get("converged") is True and wall is not None and wall <= 600 and not row.get("timeout")
    print(f"done {system} {method} s{seed} exit={proc.returncode} wall_s={wall} solved={solved}", flush=True)
    return proc.returncode


def main() -> int:
    status = 0
    for system, method, seed in CELLS:
        code = launch(system, method, seed)
        if code not in (0, 1):
            status = code
    return status


if __name__ == "__main__":
    raise SystemExit(main())
