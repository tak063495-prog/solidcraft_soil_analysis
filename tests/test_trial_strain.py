"""Kinematic patch tests with straight-sided linear and quadratic tetrahedra."""

import unittest
from fractions import Fraction
from itertools import combinations, permutations

from scripts.check_trial_strain import face_rule
from scripts.trial_strain import element, render, strain, vector

VERTICES = [(0, 0, 0), (3, 0, 0), (1, 2, 0), (0, 1, 2)]
IDS = list(range(4))


def mesh():
    nodes = [vector(p) for p in VERTICES]
    for i, j in combinations(IDS, 2):
        nodes.append(
            tuple((a + b) / 2 for a, b in zip(nodes[i], nodes[j], strict=True))
        )
    return nodes


class StrainTests(unittest.TestCase):
    def test_linear_rigid_body(self):
        nodes = mesh()
        u = [(2 - 5 * y - 2 * z, 7 + 5 * x + z, 2 * x - y) for x, y, z in nodes]
        for quad in (None, list(range(10))):
            volume, weights = element(nodes, IDS, quad)
            self.assertEqual(volume, 2)
            self.assertEqual(strain(weights, u), (0,) * 7)

    def test_sign_and_engineering_shear(self):
        nodes = mesh()
        u = [
            (x - 2 * y + 3 * z, 4 * x - 3 * y - z, -x + 3 * y + 7 * z)
            for x, y, z in nodes
        ]
        for quad in (None, list(range(10))):
            _, weights = element(nodes, IDS, quad)
            self.assertEqual(strain(weights, u), (1, -3, 7, 2, 2, 2, 5))

    def test_linear_gradient_average_and_numbering(self):
        nodes = mesh()
        u = [
            (x * x + 2 * y * z, y * y + 3 * x * z, z * z + 4 * x * y)
            for x, y, z in nodes
        ]
        x, y, z = [sum(a) / 4 for a in zip(*nodes[:4], strict=True)]
        expected = 2 * x, 2 * y, 2 * z, 5 * z, 7 * x, 6 * y, 2 * (x + y + z)
        for vertices in permutations(IDS):
            ids = [*vertices, 7, 4, 6, 9, 8, 5]
            volume, weights = element(nodes, list(vertices), ids)
            self.assertEqual(strain(weights, u), expected)
            self.assertEqual(volume, 2)

    def test_independent_face_integration(self):
        nodes = mesh()
        for quadratic in (False, True):
            ids = list(range(10)) if quadratic else IDS
            for order in (IDS, IDS[::-1]):
                tet = order + ids[4:]
                weights, area = face_rule(nodes, tet)
                vol, derivatives = element(nodes, order, tet if quadratic else None)
                self.assertEqual(area, vol)
                self.assertEqual({i: tuple(v) for i, v in weights.items()}, derivatives)

    def test_quadratic_centroid(self):
        nodes = mesh()
        u = [(Fraction(i), Fraction(i * i), Fraction(-i)) for i in range(10)]
        _, weights = element(nodes, IDS, list(range(10)))
        original = strain(weights, u)
        u[0] = (2, 3, 4)
        self.assertEqual(strain(weights, u), original)
        u[6] = (3, 2, 1)
        self.assertNotEqual(strain(weights, u), original)

    def test_bad_geometry(self):
        nodes = mesh()
        for bad in (
            [0, 1, 2, 2],
            [0, 1, 2, 4],
            [0, 1, 2, True],
            [1, 2, -1, 0],
            [0, 1, 2, 10],
        ):
            with self.assertRaises(ValueError):
                element(nodes, bad)
        for bad in (IDS * 2 + [0, 1], list(range(9)), [1, 0, 2, 3, 4, 5, 6, 7, 8, 9]):
            with self.assertRaises(ValueError):
                element(nodes, IDS, bad)
        nodes[5] = (0, 0, 0)
        with self.assertRaisesRegex(ValueError, "edge midpoints"):
            element(nodes, IDS, list(range(10)))

    def test_invalid_vectors_and_missing_frames(self):
        for bad in (
            [1, 2],
            [1, 2, 3, 4],
            [0, None, 0],
            [0, float("nan"), 0],
            [False, 2, 3],
            [1, 2, float("inf")],
        ):
            with self.assertRaises(ValueError):
                vector(bad)
        with self.assertRaisesRegex(ValueError, "29 trial stages"):
            render([])
