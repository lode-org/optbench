#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "ase>=3.23",
#   "readcon-chemfiles",
#   "numpy",
#   "torch",
# ]
#
# [[tool.uv.index]]
# name = "pytorch-cpu"
# url = "https://download.pytorch.org/whl/cpu"
# explicit = true
#
# [tool.uv.sources]
# torch = { index = "pytorch-cpu" }
# ///
"""Probe: import torch, UMA calculator, one energy, then CatLearn."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--step", choices=["torch", "calc", "energy", "catlearn", "all"], default="all")
    p.add_argument("--model", type=Path)
    p.add_argument("--engine", type=Path)
    p.add_argument("--schema", type=Path)
    p.add_argument("--reactant", type=Path)
    p.add_argument("--catlearn-root", type=Path)
    p.add_argument("--calc-dir", type=Path)
    args = p.parse_args()
    print("step", args.step, flush=True)
    if args.step in ("torch", "all"):
        import torch

        print("torch", torch.__version__, "cuda", torch.cuda.is_available(), flush=True)
        if args.step == "torch":
            return 0
    if args.calc_dir:
        sys.path.insert(0, str(args.calc_dir.resolve()))
    if args.step in ("calc", "energy", "all"):
        from rgpot_uma_calculator import UmaEngineCalculator

        print("imported UmaEngineCalculator", flush=True)
        calc = UmaEngineCalculator(args.model, args.engine, args.schema)
        print("created calculator", flush=True)
        if args.step == "calc":
            return 0
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        from run_mlneb_cell import read_con

        atoms = read_con(args.reactant)
        atoms.calc = calc
        e = atoms.get_potential_energy()
        print("energy", e, "calls", calc.oracle_calls, flush=True)
        if args.step == "energy":
            return 0
    if args.catlearn_root:
        sys.path.insert(0, str(args.catlearn_root.resolve()))
    print("importing MLNEB", flush=True)
    from catlearn.activelearning.mlneb import MLNEB

    print("imported MLNEB", MLNEB, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
