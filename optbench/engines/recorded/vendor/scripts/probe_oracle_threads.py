#!/usr/bin/env python3
"""Time one packaged-UMA energy+force call against the torch thread count.

The oracle is the one the baselines and the GP boards share: a traced package
evaluated by the rgpot engine (umaRuns/workflow/scripts/baseline_oracle.py).
For each system and thread count: three warm-up calls, then --calls timed
calls on geometries displaced by 0.01 A so no result is reused. One JSON line
per (system, threads) with the mean, standard deviation and minimum call time.
Run it on an exclusive node, inside a job, under the runtime prefix's python
with GPR_NATIVE_SOURCE and GPR_NATIVE_BUILD set.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "umaRuns/workflow/scripts"))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--structure", action="append", required=True,
                    help="LABEL=GEOMETRY.con=PACKAGE.pt2[=BOX]; repeatable")
    ap.add_argument("--threads", type=int, nargs="+", default=[1, 2, 4, 8, 16, 24, 48])
    ap.add_argument("--calls", type=int, default=8)
    ap.add_argument("--task", default="omol")
    args = ap.parse_args(argv)

    from ase.io import read
    from baseline_oracle import make_oracle

    rng = np.random.default_rng(0)
    for spec in args.structure:
        label, geom, package, *box = spec.split("=")
        atoms = read(geom)
        calc = make_oracle(package, args.task, 0, 1, threads=1,
                           box=float(box[0]) if box else 25.0)
        atoms.calc = calc
        base = atoms.get_positions().copy()
        import torch

        for n in args.threads:
            torch.set_num_threads(n)
            times = []
            for k in range(3 + args.calls):
                atoms.set_positions(base + rng.normal(0.0, 0.01, base.shape))
                t0 = time.perf_counter()
                atoms.get_forces()
                atoms.get_potential_energy()
                dt = time.perf_counter() - t0
                if k >= 3:
                    times.append(dt)
            print(json.dumps({"label": label, "natoms": len(atoms), "threads": n,
                              "torch_threads_reported": torch.get_num_threads(),
                              "mean_s": float(np.mean(times)), "std_s": float(np.std(times)),
                              "min_s": float(np.min(times)), "calls": args.calls}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
