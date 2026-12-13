"""Checks for the signed contraction of two nonsymmetric constrained tangents."""

import unittest

import numpy as np
from scipy.sparse import csr_matrix
from tangent_audit import POINT, parse, split
from tangent_case import directions


class Algebra(unittest.TestCase):
    def test_cross_projection_is_exact_for_different_nonsymmetric_tangents(self):
        a = csr_matrix([[3.0, -0.5], [1.5, 2.0]])
        b = csr_matrix([[-1.0, 1.0], [-2.0, 4.0]])
        v = np.array([0.8, 0.6])
        u = np.array([0.6, -0.8])
        initial, l, _ = directions(a, v, u)
        final, _, r = directions(b, v, u)
        np.testing.assert_allclose(a.T @ l, initial["kn_m"] * v)
        np.testing.assert_allclose(b @ r, final["kn_m"] * u)
        self.assertAlmostEqual(u @ l, 1.0)
        self.assertAlmostEqual(v @ r, 1.0)
        self.assertAlmostEqual(l @ ((b - a) @ r), final["kn_m"] - initial["kn_m"])
        self.assertNotAlmostEqual(u @ ((b - a) @ v), final["kn_m"] - initial["kn_m"])


class PointFile(unittest.TestCase):
    def setUp(self):
        self.data = np.zeros(2, dtype=POINT)
        self.data["quadrature"] = [0, 1]
        self.data["volume"] = 1.0
        self.data["substeps"] = [1, 2]
        self.data["states"]["path"] = [[1, 2], [12, 22]]
        self.data["states"]["crossed"][1, 1] = 12

    def read(self):
        return parse(self.data.tobytes(), np.array([1, 2]), size=2)

    def test_earlier_transition_hidden_by_final_return(self):
        masks = split(self.read())
        self.assertEqual(masks["last_changed"].tolist(), [True, False])
        self.assertEqual(masks["history_changed"].tolist(), [True, True])
        self.assertEqual(masks["component_crossed"].tolist(), [False, True])
        self.assertEqual(masks["subdivided"].tolist(), [False, True])

    def test_bad_code(self):
        for value in [0, 1, 10, 100, 102, 222]:
            self.data["states"]["path"][1, 0] = value
            with self.subTest(value=value), self.assertRaises(ValueError):
                self.read()

    def test_bad_counts(self):
        for name, value in (
            ("element", 1),
            ("quadrature", 0),
            ("substeps", 1),
            ("volume", 0.0),
        ):
            with self.subTest(name=name), self.assertRaises(ValueError):
                data = self.data.copy()
                data[name][1] = value
                parse(data.tobytes(), np.array([1, 2]), size=2)

    def test_bad_crossing(self):
        self.data["states"]["crossed"][1, 1] = 13
        with self.assertRaises(ValueError):
            self.read()

    def test_partial(self):
        with self.assertRaises(ValueError):
            parse(self.data.tobytes()[:-1], np.array([1, 2]), size=2)

    def test_nonfinite_component(self):
        self.data["states"]["tensor"][0, 1, 2] = np.nan
        with self.assertRaises(ValueError):
            self.read()
