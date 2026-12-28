"""An analytical radial saddle for the molecular arm tests."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
from ase.calculators.calculator import Calculator, all_changes

ROOT = Path(__file__).resolve().parents[1]


class RadialSaddle(Calculator):
    implemented_properties = ["energy", "forces"]

    def __init__(self):
        # ASE treats Calculator(parameters=...) as a parameter file.
        super().__init__()
        self.use_cache = True

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        delta = atoms.positions[1] - atoms.positions[0]
        radius = np.linalg.norm(delta)
        value = radius - 0.74
        derivative = 4 * value**3 - 2 * value
        force = derivative * delta / radius
        self.results = {
            "energy": float(value**4 - value * value),
            "forces": np.array([force, -force]),
        }


def load_builder(folder: str, name: str):
    path = ROOT / "codes" / folder / name
    spec = importlib.util.spec_from_file_location(f"{folder}_{path.stem}", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
