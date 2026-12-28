"""The campaign oracle as an ASE calculator for the baseline methods.

The GP boards evaluate UMA through an ahead-of-time traced package loaded by
the rgpot engine. The baselines use the same package through the same engine
(``rgpot_uma_calculator.UmaEngineCalculator`` of the frozen gpr_optim source),
so every method pays the same oracle and the saddle validator measures the
same surface. The calculator pins torch to one thread when it is built; the
arm's thread count is applied after construction.

A model name that is not a ``.pt2`` package falls back to the fairchem ASE
calculator, which needs a working C++ compiler for torch.compile.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

from ase.calculators.calculator import all_changes

ENGINE_REL = "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so"
SCHEMA_REL = "subprojects/rgpot/CppCore/rgpot/rpc/Potentials.capnp"


def engine_paths(source: str | Path, build: str | Path) -> tuple[Path, Path]:
    """Engine library in the packaged runtime and the schema in the source tree."""
    return Path(build) / ENGINE_REL, Path(source) / SCHEMA_REL


def make_oracle(model, task, charge, spin, threads=1, source=None, build=None, box=25.0):
    """Return an ASE calculator on ``model`` that evaluates energy and forces."""
    model = str(model)
    if not model.endswith(".pt2"):
        from uma_baker24_fsm_ric import uma_calculator

        return uma_calculator(model, task)
    source = source or os.environ["GPR_NATIVE_SOURCE"]
    build = build or os.environ["GPR_NATIVE_BUILD"]
    sys.path.insert(0, str(Path(source) / "scripts"))
    from rgpot_uma_calculator import UmaEngineCalculator  # type: ignore

    engine, schema = engine_paths(source, build)
    calc = UmaEngineCalculator(model, engine, schema, charge=int(charge),
                               spin=int(spin), task=task)
    import torch

    torch.set_num_threads(int(threads))

    # The package is traced in a cubic molecular box; the engine reads the
    # cell from the atoms. Geometries without a cell are evaluated in that box.
    real = calc.calculate

    def calculate(atoms=None, properties=None, system_changes=all_changes):
        if atoms is not None and not atoms.cell.any():
            atoms = atoms.copy()
            atoms.set_cell([float(box)] * 3)
        return real(atoms, properties, system_changes)

    calc.calculate = calculate
    return calc
