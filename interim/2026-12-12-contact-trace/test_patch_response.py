"""Check oriented subtriangle responses and the integrated absolute load operator."""

import unittest
from types import SimpleNamespace

import numpy as np
from normal_rational import basis, split
from patch_response import ROUND, WEIGHT_DEPTH, K, coefficients, operator, patch_gain


class PatchResponse(unittest.TestCase):
    def test_subdivision_order(self):
        root, d = basis()[0]
        for first in range(4):
            for last in range(4):
                h, unit = coefficients(2, first * 4 + last)
                np.testing.assert_array_equal(h, split()[last] @ split()[first] @ root)
                self.assertEqual(unit, 256 * d)
                self.assertTrue(np.all(h.sum(axis=1) == unit))
        with self.assertRaises(ValueError):
            coefficients(2, 16)

    def test_signed_matrix_envelope(self):
        rng = np.random.default_rng(841)
        h, d = coefficients(3, 29)
        m = rng.integers(-2000, 2001, size=(15, 3, 25, 2)).astype(object)
        e = rng.integers(0, 9, size=(3, 25, 2)).astype(object)
        upper = np.array(patch_gain(h, m, e) / d, float)
        for weights in [*np.eye(15), *rng.dirichlet(np.ones(15), 30)]:
            values = weights @ np.array(h / d, float)
            perturbed = m + (2 * rng.integers(0, 2, size=m.shape) - 1) * e
            v = np.tensordot(values, np.array(perturbed, float), axes=1)
            norm = np.linalg.norm(
                v[:2].transpose(1, 0, 2), 2, axis=(1, 2)
            ) + 1.5 * np.linalg.norm(v[2], axis=1)
            self.assertTrue(np.all(norm <= upper))
        with self.assertRaises(ValueError):
            patch_gain(h, m, -e)

    def test_constant_response_over_one_patch(self):
        # Unit jump in x at all interpolation sites. Integrate two depth-8
        # children and compare with the analytic area, including a shared node.
        m = np.zeros((25, 3, 25, 2), object)
        m[:, 0, 4, 0] = ROUND
        e = np.zeros((3, 25, 2), object)
        cells = {(0, 0), (0, 1), (1, 3)}
        ids = np.array([np.arange(15), np.arange(10, 25)])
        support = SimpleNamespace(cells=cells, ix=ids)
        a, d = operator(support, (m, e), 5)
        h, unit = coefficients(5, 0)
        high = np.zeros(25, object)
        for face, _ in cells:
            high[ids[face]] += abs(h).max(axis=0)
        expected = high * K * d
        actual = a[:, 4] * (unit * 2 * 4**WEIGHT_DEPTH)
        self.assertTrue(np.all(actual >= expected))
        self.assertTrue(np.all((actual - expected) * 10**14 <= expected))
        with self.assertRaises(ValueError):
            operator(SimpleNamespace(cells=set()), (m, e))
