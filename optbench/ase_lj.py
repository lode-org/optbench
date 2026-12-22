"""ASE's Lennard-Jones calculator with the same bits on every host.

``ase.calculators.lj.LennardJones`` (ASE 3.29.0) raises each pair's
``σ²/r²`` to the third power with ``np.power``, which NumPy dispatches by
CPU, and takes its cutoff constants from libm ``pow``. On the committed LJ38
starts its energies and forces change with the host's vector extensions.
This calculator does ASE's operations in ASE's order, with the third
power from :func:`optbench.surfaces.shared_pow` and the cutoff powers
rounded once from their exact rational values. For a cluster, with either
cutoff, its energies and forces are therefore ASE's bits on hosts where NumPy
runs its AVX-512 power loop, and those bits on every other host.

A periodic cell also takes ASE through BLAS and LAPACK, which pick their
kernels by CPU: the neighbour order follows positions wrapped with a linear
solve, and the lattice offsets, the stress and the volume are matrix products
and a determinant. Here the neighbours are sorted and end at ``rc``, the
products are written out, and the volume is the exact determinant rounded
once. The periodic results are the same on every host and differ from ASE's
only by rounding.
"""

from __future__ import annotations

from fractions import Fraction

import numpy as np
from ase.calculators.calculator import Calculator, all_changes
from ase.calculators.lj import LennardJones as AseLennardJones
from ase.neighborlist import NeighborList
from ase.stress import full_3x3_to_voigt_6_stress

from optbench.surfaces import shared_pow


class LennardJones(AseLennardJones):
    """ASE's calculator: its parameters, defaults, cutoffs and results."""

    def calculate(self, atoms=None, properties=None, system_changes=all_changes):
        Calculator.calculate(self, atoms, properties, system_changes)

        natoms = len(self.atoms)
        sigma = self.parameters.sigma
        epsilon = self.parameters.epsilon
        rc = self.parameters.rc
        smooth = self.parameters.smooth
        periodic = bool(self.atoms.pbc.any())
        if self.nl is None or "numbers" in system_changes or "pbc" in system_changes:
            self.nl = NeighborList(
                [rc / 2] * natoms, sorted=periodic, self_interaction=False, bothways=True
            )
        self.nl.update(self.atoms)

        positions = self.atoms.positions
        cell = self.atoms.cell.array
        # no lattice, no stress
        lattice = self.atoms.cell.rank == 3
        sigma2 = sigma * sigma
        rc2 = rc * rc
        if smooth:
            ro2 = self.parameters.ro * self.parameters.ro
            width3 = float(Fraction(rc2 - ro2) ** 3)
        else:
            ratio = Fraction(sigma / rc)
            e0 = 4 * epsilon * (float(ratio**12) - float(ratio**6))

        energies = np.zeros(natoms)
        forces = np.zeros((natoms, 3))
        stresses = np.zeros((natoms, 3, 3))
        for ii in range(natoms):
            neighbors, offsets = self.nl.get_neighbors(ii)
            vectors = positions[neighbors] + _translations(offsets, cell) - positions[ii]
            r2 = (vectors**2).sum(1)
            if periodic:
                # The list holds pairs past rc, and whether it holds one at its
                # own radius depends on the wrapped positions. Such a zero
                # would still move the other terms within NumPy's pairwise sum.
                inside = r2 <= rc2
                vectors, r2 = vectors[inside], r2[inside]
            c6 = shared_pow(sigma2 / r2, 3.0)
            c6[r2 > rc2] = 0.0
            c12 = c6**2
            pair_energies = 4 * epsilon * (c12 - c6)
            pair_forces = -24 * epsilon * (2 * c12 - c6) / r2
            if smooth:
                cutoff, slope = _smooth_cutoff(r2, rc2, ro2, width3)
                pair_forces = cutoff * pair_forces + 2 * slope * pair_energies
                pair_energies *= cutoff
            else:
                pair_energies -= e0 * (c6 != 0.0)
            pair_forces = pair_forces[:, np.newaxis] * vectors
            energies[ii] += 0.5 * pair_energies.sum()
            forces[ii] += pair_forces.sum(axis=0)
            if lattice:
                products = pair_forces[:, :, np.newaxis] * vectors[:, np.newaxis, :]
                stresses[ii] += 0.5 * products.sum(axis=0)

        if lattice:
            volume = _volume(cell)
            stresses = full_3x3_to_voigt_6_stress(stresses)
            self.results["stress"] = stresses.sum(axis=0) / volume
            self.results["stresses"] = stresses / volume
        energy = energies.sum()
        self.results["energy"] = energy
        self.results["energies"] = energies
        self.results["free_energy"] = energy
        self.results["forces"] = forces


def _translations(offsets: np.ndarray, cell: np.ndarray) -> np.ndarray:
    """``offsets @ cell``. BLAS fuses these products on the hosts that can."""
    return offsets[:, :1] * cell[0] + offsets[:, 1:2] * cell[1] + offsets[:, 2:] * cell[2]


def _smooth_cutoff(
    r2: np.ndarray, rc2: float, ro2: float, width3: float
) -> tuple[np.ndarray, np.ndarray]:
    """ASE's ``cutoff_function`` and its derivative by ``r²``.

    ``width3`` is ``(rc² - ro²)³``, which ASE takes from libm ``pow``.
    """
    inner, outer = r2 < ro2, r2 < rc2
    value = (rc2 - r2) ** 2 * (rc2 + 2 * r2 - 3 * ro2) / width3
    slope = 6 * (rc2 - r2) * (ro2 - r2) / width3
    return (
        np.where(inner, 1.0, np.where(outer, value, 0.0)),
        np.where(inner, 0.0, np.where(outer, slope, 0.0)),
    )


def _volume(cell: np.ndarray) -> float:
    """The cell volume, exact until its one rounding. ``np.linalg.det`` is LAPACK."""
    (a, b, c), (d, e, f), (g, h, i) = ([Fraction(x) for x in row] for row in cell.tolist())
    return float(abs(a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)))
