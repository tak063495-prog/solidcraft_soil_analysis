import unittest

import numpy as np
from normal_distance import distance_terms, summary, tests


class NormalDistanceTests(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(841)
        self.k = np.diag([3.0, 2.0, 5.0, 1.0, 2.0, 3.0])
        self.jump = np.array(
            [[1.0, -1.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 1.0, -1.0, 0.0, 0.0]]
        )
        self.lift = np.eye(6)[:, :5]
        self.lift[5] = self.lift[4]
        self.shape = self.rng.normal(size=(8, 2))
        self.mass = self.shape.T @ self.shape
        self.kn = 2.0

    def test_arbitrary_closed_regions_and_tangential_load(self):
        rng = self.rng
        n = 64
        delta = rng.normal(size=(n, 6))
        gap = delta @ self.jump.T @ self.shape.T
        frac = rng.random(gap.shape)
        frac[:2] = [np.zeros(8), np.ones(8)]
        normal = (gap * frac) @ self.shape * self.kn
        force_error = rng.normal(size=normal.shape) * 1e-2
        bulk_error = rng.normal(size=delta.shape) * 1e-2
        r = delta @ self.k.T + (normal + force_error) @ self.jump + bulk_error
        shear = rng.normal(size=n) * 1000
        r[:, 4] += shear
        r[:, 5] -= shear
        for probe, lam in tests(self.k, self.jump, self.lift, self.mass, self.kn):
            v = rng.normal(size=(n, 2)) @ probe.T
            np.testing.assert_array_equal(v[:, 4], v[:, 5])
            lower, _ = distance_terms(
                v,
                r,
                np.linalg.norm(force_error, axis=1),
                np.linalg.norm(bulk_error, axis=1),
                self.k,
                self.jump,
                self.mass,
                self.kn,
                lam,
            )
            self.assertTrue(np.all(lower <= np.linalg.norm(delta, axis=1)))
            self.assertTrue(np.any(lower > 0))

    def test_force_uncertainty_and_zero(self):
        x = np.array([[1.0, 0.0]])
        v = x @ self.jump
        args = (
            self.k,
            self.jump,
            self.mass,
            self.kn,
            np.linalg.eigvalsh(self.mass)[-1],
        )
        for z in (v, np.zeros_like(v)):
            low, _ = distance_terms(z, v, np.ones(1), np.zeros(1), *args)
            self.assertEqual(low[0], 0.0)
        with self.assertRaises(ValueError):
            distance_terms(v, v, -np.ones(1), np.zeros(1), *args)

    def test_strict_exclusion(self):
        m = summary(
            np.array([0.0, 10.0, 11.0, 12.0]), np.array([False, True, True, False])
        )
        self.assertEqual(m["outside"], 1)
        self.assertEqual(m["peak_nm"], {"step": 3, "value": 11.0})
        self.assertEqual(m["first_outside"], 3)

    def test_distinct_and_positive(self):
        with self.assertRaises(AssertionError):
            list(tests(self.k, 2 * self.jump, self.lift, self.mass, self.kn))
        with self.assertRaises(ValueError):
            list(tests(self.k, self.jump, self.lift, -self.mass, self.kn))
