import unittest

import numpy as np
from scipy.optimize import check_grad

from braq.physics import G, Track, cycloid
from braq.search import objective, optimize


class PhysicsTests(unittest.TestCase):
    def test_straight_arrival_and_position(self):
        track = Track([0, 4], [0, 3])
        expected_time = np.sqrt(50/(3*G))
        self.assertAlmostEqual(track.duration, expected_time, places=13)
        location, speed = track.sample([0, expected_time/2, expected_time, 2*expected_time])
        np.testing.assert_allclose(location, [[0, 0], [1, .75], [4, 3], [4, 3]], atol=1e-12)
        np.testing.assert_allclose(speed, np.sqrt(6*G)*np.array([0, .5, 1, 1]), atol=1e-12)

    def test_reject_unphysical_guides(self):
        for x, y in [([0, 1], [0, 0]), ([0, 1], [0, -1]), ([0, 0], [0, 1])]:
            with self.subTest(y=y), self.assertRaises(ValueError):
                Track(x, y)

    def test_uphill_segment_and_energy(self):
        track = Track([0, 1, 3], [0, 4, 3])
        t = np.linspace(0, track.duration, 501)
        pos, v = track.sample(t)
        self.assertTrue(np.all(np.diff(pos[:, 0]) > 0))
        self.assertLess(v[-1], v.max())
        np.testing.assert_allclose(.5*v**2, G*pos[:, 1], atol=1e-12)

    def test_analytic_gradient(self):
        x = np.array([0, .1, 1, 2, 4])
        depth = np.array([.5, 1.5, 2.8])
        mismatch = check_grad(lambda y: objective(y, x, 3)[0],
                              lambda y: objective(y, x, 3)[1], depth)
        self.assertLess(mismatch, 1e-7)

    def test_cycloid_and_refined_blind_search(self):
        _, _, best = optimize(4, 3)
        curve, time, _, theta = cycloid(4, 3)
        self.assertTrue(0 < theta < 2*np.pi)
        np.testing.assert_allclose(curve[[0, -1]], [[0, 0], [4, 3]], atol=1e-11)
        errors = [t-time for t, _ in best.values()]
        self.assertTrue(0 < errors[-1] < errors[1] < errors[0] < .001)


if __name__ == "__main__":
    unittest.main()
