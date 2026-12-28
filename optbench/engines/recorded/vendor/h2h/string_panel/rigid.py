"""Perpendicular projector about the center of mass.

The ML-FSM projector builds rotation vectors from the inertia tensor about
the lab origin. A molecule placed in the panel's 30 A box then keeps its
rigid rotation, and one L-BFGS iteration leaves the highest node on a
higher-order ridge. This projector removes translation and rotation about
the center of mass and leaves a bond stretch in place.
"""
from __future__ import annotations

import numpy as np
from numpy.typing import NDArray


def generate_project_rt(xyz: NDArray[np.floating]) -> NDArray[np.floating]:
    """Projector orthogonal to rigid motion about the center of mass."""
    coords = np.asarray(xyz, dtype=float)
    centered = coords - np.mean(coords, axis=0, keepdims=True)
    n_atoms = centered.shape[0]
    modes = np.zeros((6, n_atoms * 3))
    for axis in range(3):
        modes[axis, axis::3] = 1.0
    modes[3, 1::3] = -centered[:, 2]
    modes[3, 2::3] = centered[:, 1]
    modes[4, 0::3] = centered[:, 2]
    modes[4, 2::3] = -centered[:, 0]
    modes[5, 0::3] = -centered[:, 1]
    modes[5, 1::3] = centered[:, 0]
    basis: list[NDArray[np.floating]] = []
    for mode in modes:
        vector = np.array(mode, dtype=float, copy=True)
        for kept in basis:
            vector -= kept * float(np.dot(kept, vector))
        norm = float(np.linalg.norm(vector))
        if norm > 1e-8:
            basis.append(vector / norm)
    projector = np.eye(n_atoms * 3)
    for kept in basis:
        projector -= np.outer(kept, kept)
    return projector


class MatchedEnergy:
    """Cartesian optimizer that stores the energy of the geometry it returns.

    scipy's L-BFGS-B can report the energy of a rejected trial while
    returning the previous coordinates. The string would then rank that
    node by an energy it does not have.
    """

    def __init__(self, inner):
        self.inner = inner

    def __getattr__(self, name):
        return getattr(self.inner, name)

    def optimize(self, atoms, tangent):
        final, _energy, ngrad = self.inner.optimize(atoms, tangent)
        probe = final.copy()
        probe.calc = self.inner.calc
        return final, float(probe.get_potential_energy()), ngrad
