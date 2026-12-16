import unittest
from fractions import Fraction

import numpy as np
from branch_trace import Geometry
from orientation import EDGES, certify, coefficients


class Orientation(unittest.TestCase):
    def setUp(self):
        corners = np.vstack([np.zeros(3), np.eye(3)])
        self.x = np.vstack([corners, [(corners[i] + corners[j]) / 2 for i, j in EDGES]])
        self.mesh = {"nodes": self.x.tolist(), "tetrahedra10": [list(range(10))]}
        self.active = np.array([True])
        self.probe = Geometry(self.mesh, self.active)

    def verify(self, u, expected):
        data = certify(self.mesh, self.active, u)
        self.assertEqual(data["orientation"], expected)
        self.assertAlmostEqual(
            self.probe.evaluate(u)["lower"], data["lower"], places=12
        )
        return data

    def test_affine_compression_and_translation(self):
        u = -self.x * [0.5, 0, 0.25] + [8, -2, 0.5]
        self.assertEqual(coefficients(self.x, u, range(10)), [Fraction(3, 8)] * 20)
        self.verify(u, "positive")

    def test_between_gauss_points(self):
        u = np.zeros_like(self.x)
        u[:, 0] = -0.501 * self.x[:, 0] ** 2
        data = self.verify(u, "negative_at_vertex")
        self.assertEqual(data["node"], 1)
        self.assertAlmostEqual(data["vertex_min"], -0.002)

    def test_zero_is_not_proven_inversion(self):
        u = -self.x * [0, 0, 1]
        self.verify(u, "unresolved")

    def test_unrounded_small_displacement(self):
        u = -self.x * [0, 0, 1]
        u[3, 2] = np.nextafter(-1.0, 0.0)
        u[[7, 8, 9], 2] = u[3, 2] / 2
        self.assertEqual(certify(self.mesh, self.active, u)["lower"], 2.0**-53)

    def test_non_affine_terms(self):
        for seed in range(5):
            u = np.random.default_rng(seed).normal(size=(10, 3)) * 0.01
            self.verify(u, "positive")

    def test_midpoints_required(self):
        self.mesh["nodes"][4][0] += 0.01
        with self.assertRaises(AssertionError):
            Geometry(self.mesh, self.active)
        with self.assertRaises(AssertionError):
            certify(self.mesh, self.active, np.zeros_like(self.x))

    def test_quadratic_reference_ratio(self):
        x = self.x.copy()
        x[4, 0] += 0.015625
        ratio = coefficients(x, -x * [0.5, 0, 0.25], range(10), allow_curved=True)
        self.assertEqual(ratio, [Fraction(3, 8)] * 20)
        # A reflected edge at a vertex cannot give a positive reference map.
        x[4, 0] = 0.125
        with self.assertRaisesRegex(ValueError, "undeformed"):
            coefficients(x, np.zeros_like(x), range(10), allow_curved=True)
