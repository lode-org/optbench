#!/usr/bin/env python3
"""Re-certify saved gpridge saddles with the stencil and GS2 IRC.

Search force calls and wall times already recorded are left as they are.
The saddle geometry is the center of the stencil gprn wrote.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, str(Path(__file__).resolve().parent))

from run_one import make_backend, prepare, read_con  # noqa: E402
from check import judge  # noqa: E402

CASES = json.loads(Path("/src/panel/cases.json").read_text())
BY_SYSTEM = {row["system"]: row for row in CASES}
RESULTS = Path("/src/h2h5/results/gpridge")
WORK = Path("/src/scratch/runs5/gpridge")


def main():
    paths = sorted(RESULTS.rglob("s*.json"))
    for index, path in enumerate(paths, start=1):
        record = json.loads(path.read_text())
        system = record["system"]
        seed = record["seed"]
        work = WORK / system.replace("/", "__") / f"s{seed}"
        if record.get("certificate") == "rgsaddle_gs2" and not (work / "dimer-stencil.json").is_file():
            continue
        stencil = work / "dimer-stencil.json"
        if not stencil.is_file():
            stencil = work / "oracle-stencil.json"
        if not stencil.is_file():
            print(f"{index} {system} s{seed} missing stencil", flush=True)
            continue
        case = dict(BY_SYSTEM[system])
        case["oracle_stencil"] = str(stencil)
        payload = json.loads(stencil.read_text())
        reactant = prepare(read_con(case["reactant"]), case)
        product = prepare(read_con(case["product"]), case)
        saddle = prepare(read_con(case["reactant"]), case)
        import numpy as np
        saddle.set_positions(np.asarray(payload["positions_A"][0], dtype=float).reshape(-1, 3))
        backend = make_backend(
            type("Args", (), {"backend": "uma", "model_root": "/src/payload/data"})(),
            case, saddle)
        saddle.calc = backend
        verdict = judge(saddle, reactant, product, case)
        record["saddle_energy"] = float(saddle.get_potential_energy())
        record.update({key: value for key, value in verdict.items() if key != "connectivity"})
        link = verdict["connectivity"]
        if link:
            record.update({key: link[key] for key in (
                "minimizer", "forward_steps", "reverse_steps", "connected_same_endpoints")})
            record["gs2_branches"] = link["branches"]
        record["converged"] = verdict["passed"]
        record["error"] = verdict["error"]
        record["certificate"] = "rgsaddle_gs2"
        path.write_text(json.dumps(record, indent=2) + "\n")
        print(f"{index}/{len(paths)} {system} s{seed} passed={verdict['passed']} {verdict['error']}", flush=True)


if __name__ == "__main__":
    main()
