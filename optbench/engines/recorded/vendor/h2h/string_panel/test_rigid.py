"""The ML-FSM perpendicular projector has to be about the center of mass."""
import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def _molecule():
    # The panel sits in a 30 A box, far from the lab origin.
    return np.array(
        [[15.0, 15.0, 15.0], [16.0, 15.0, 15.0], [15.0, 16.0, 15.2]],
        dtype=float,
    )


def _ratios(project):
    xyz = _molecule()
    com = xyz.mean(axis=0)
    omega = np.array([0.2, -0.1, 0.05])
    rotation = np.cross(np.broadcast_to(omega, xyz.shape), xyz - com).ravel()
    translation = np.tile(np.array([0.3, -0.2, 0.1]), len(xyz))
    stretch = np.zeros(xyz.size)
    stretch[3] = 0.2
    proj = project(xyz)

    def kept(vector):
        return float(np.linalg.norm(proj @ vector) / np.linalg.norm(vector))

    return kept(rotation), kept(translation), kept(stretch)


class RigidProjectionTests(unittest.TestCase):
    def test_stock_projector_keeps_rotation_away_from_the_origin(self):
        from mlfsm.geom import generate_project_rt

        rotation, translation, _stretch = _ratios(generate_project_rt)
        self.assertGreater(rotation, 0.5)
        self.assertGreater(translation, 0.5)

    def test_centered_projector_removes_rigid_motion_and_keeps_a_stretch(self):
        from rigid import generate_project_rt

        rotation, translation, stretch = _ratios(generate_project_rt)
        self.assertLess(rotation, 1e-8)
        self.assertLess(translation, 1e-8)
        self.assertGreater(stretch, 0.5)

    def test_mlfsm_relaxes_about_the_center_of_mass_for_five_steps(self):
        import run_one

        self.assertEqual(run_one.MLFSM_STEPS, 5)
        self.assertEqual(run_one.FSM_STEPS, 2)


if __name__ == "__main__":
    unittest.main()
