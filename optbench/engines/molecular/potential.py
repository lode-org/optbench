"""UMA omol packages used by the Sella endpoint-matrix arm.

Each reaction is an AOTInductor ``.pt2`` traced for ``uma-s-1p1`` / ``omol``.
The edge list stored in the package is the complete directed graph
(``n * (n - 1)`` edges). ``libuma_engine.so`` is not in the Zenodo payload,
so the package is evaluated with ``torch._inductor.aoti_load_package``
under torch 2.8.0, the version that loads these binaries.
"""
from __future__ import annotations

import json
import zipfile
from pathlib import Path

import numpy as np

from optbench.engines.molecular.protocol import force_deadline

ELEMENTS = {
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al",
    "Si", "P", "S", "Cl", "Ar", "K", "Ca", "Br", "I",
}


def read_con(path: Path):
    """Read an eOn/readcon geometry. Atom order follows the trailing index."""
    lines = Path(path).read_text().splitlines()
    box = None
    symbol = None
    rows = []
    for line in lines:
        parts = line.split()
        if len(parts) == 1 and parts[0] in ELEMENTS:
            symbol = parts[0]
            continue
        if not parts or symbol is None or line.startswith("Coordinates"):
            if len(parts) == 3:
                try:
                    lengths = [float(part) for part in parts]
                except ValueError:
                    continue
                cubic = max(lengths) - min(lengths) < 1e-8 and lengths[0] >= 10.0
                angles = abs(lengths[0] - 90.0) < 1e-6
                if box is None and cubic and not angles:
                    box = float(lengths[0])
            continue
        if len(parts) < 4:
            continue
        try:
            x, y, z = (float(parts[0]), float(parts[1]), float(parts[2]))
            index = int(float(parts[-1]))
        except ValueError:
            continue
        rows.append((index, symbol, (x, y, z)))
    if not rows:
        raise ValueError(f"no coordinates in {path}")
    rows.sort(key=lambda row: row[0])
    from ase import Atoms

    length = 0.0 if box is None else float(box)
    atoms = Atoms(
        symbols=[row[1] for row in rows],
        positions=[row[2] for row in rows],
        cell=[length, length, length],
        pbc=[False, False, False],
    )
    return atoms, box


def package_metadata(path: Path) -> dict:
    with zipfile.ZipFile(path) as archive:
        name = next(item for item in archive.namelist() if item.endswith("wrapper_metadata.json"))
        meta = json.loads(archive.read(name))
    shapes = meta["shapes"]
    if isinstance(shapes, str):
        shapes = json.loads(shapes.replace("'", '"'))
    meta["shapes"] = shapes
    return meta


try:
    from ase.calculators.calculator import Calculator as _Calculator
    from ase.calculators.calculator import all_changes
except ImportError:
    _Calculator = object
    all_changes = ("positions", "numbers", "cell", "pbc")


class UmaPackageCalculator(_Calculator):
    """One traced UMA package. Energy and forces are the package outputs."""

    implemented_properties = ["energy", "forces"]

    def __init__(self, package: Path, charge: int, spin: int):
        # ASE treats Calculator(parameters=...) as a parameter file.
        super().__init__()
        self.use_cache = True
        import torch

        torch.set_num_threads(1)
        self.package = Path(package)
        meta = package_metadata(self.package)
        shapes = meta["shapes"]
        self.n_atoms = int(shapes["pos"][0])
        self.n_edges = int(shapes["edge_index"][1])
        if self.n_edges != self.n_atoms * (self.n_atoms - 1):
            raise ValueError(
                f"{self.package.name} edge count {self.n_edges} is not the complete graph"
            )
        if int(meta["charge"]) != int(charge) or int(meta["spin"]) != int(spin):
            raise ValueError(
                f"{self.package.name} was traced at charge {meta['charge']} spin {meta['spin']}"
            )
        self.charge = int(charge)
        self.spin = int(spin)
        self.box = float(meta["molecular_box"])
        self.cutoff = float(meta["cutoff"])
        self.task = meta["task_name"]
        self._torch = torch
        self.model = torch._inductor.aoti_load_package(str(self.package))
        neighbors = []
        centers = []
        for center in range(self.n_atoms):
            for neighbor in range(self.n_atoms):
                if neighbor != center:
                    neighbors.append(neighbor)
                    centers.append(center)
        self.edge_index = torch.tensor([neighbors, centers], dtype=torch.int64)
        self.cell_offsets = torch.zeros((self.n_edges, 3), dtype=torch.float32)

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        force_deadline.check()
        super().calculate(atoms, properties, system_changes)
        torch = self._torch
        if len(atoms) != self.n_atoms:
            raise ValueError(f"{self.package.name} expects {self.n_atoms} atoms")
        positions = np.asarray(atoms.get_positions(), dtype=np.float32)
        pos = torch.tensor(positions, dtype=torch.float32)
        numbers = torch.tensor(atoms.get_atomic_numbers(), dtype=torch.int64)
        cell = torch.eye(3, dtype=torch.float32).unsqueeze(0) * self.box
        pbc = torch.zeros((1, 3), dtype=torch.bool)
        charge = torch.tensor([self.charge], dtype=torch.int64)
        spin = torch.tensor([self.spin], dtype=torch.int64)
        batch = torch.zeros(self.n_atoms, dtype=torch.int64)
        natoms = torch.tensor([self.n_atoms], dtype=torch.int64)
        energy, forces = self.model(
            pos, numbers, cell, pbc, self.edge_index, self.cell_offsets,
            charge, spin, batch, natoms,
        )
        self.results = {
            "energy": float(energy.detach().reshape(-1)[0]),
            "forces": forces.detach().to(dtype=torch.float64).cpu().numpy().reshape(-1, 3).copy(),
        }
