"""Check partial P4 Bernstein products against direct child restrictions."""

import unittest
from types import SimpleNamespace

import numpy as np
from normal_rational import basis, split
from patch_moments import DEN, gram, occupied, operator
from patch_response import operator as maximum_operator


class BernsteinArea(unittest.TestCase):
    def test_reference_mass(self):
        h, d = basis()[0]
        a, m = basis()[1]
        # Convert the mean over the triangle to the integral (area 1/2).
        np.testing.assert_array_equal(m * h.T @ gram() @ h, 2 * d * d * DEN * a)
        self.assertEqual(gram().sum(), DEN)
        self.assertTrue(np.all(gram() > 0))
        self.assertTrue(np.all(gram().sum(axis=0) * 15 == DEN))

    def test_uneven_occupancy(self):
        for depth, mask in [
            (0, 1),
            (1, 5),
            (1, 15),
            (2, 0x9F03),
            (3, 0xFFE741320903FCB1),
        ]:
            total = np.zeros((15, 15), object)
            for leaf in range(4**depth):
                if not mask & (1 << leaf):
                    continue
                h = np.eye(15, dtype=int).astype(object)
                for level in reversed(range(depth)):
                    h = split()[(leaf // 4**level) % 4] @ h
                total += h.T @ gram() @ h
            actual = occupied(depth, mask)
            np.testing.assert_array_equal(actual, total)
            self.assertEqual(actual.sum(), mask.bit_count() * 16 ** (2 * depth) * DEN)
        for bad in (0, -1, 2**17):
            with self.assertRaises(ValueError):
                occupied(2, bad)

    def test_bound_no_larger_than_independent_maxima(self):
        rng = np.random.default_rng(842)
        ids = np.array([np.arange(15), np.arange(10, 25)])
        support = SimpleNamespace(cells={(0, 3), (0, 17), (1, 2), (1, 3314)}, ix=ids)
        paired = (
            rng.integers(-999, 1000, size=(25, 3, 25, 2)).astype(object),
            rng.integers(0, 5, size=(3, 25, 2)).astype(object),
        )
        old, scale = maximum_operator(support, paired)
        new, unit = operator(support, paired)
        self.assertTrue(np.all(new >= 0))
        self.assertTrue(np.all(new * scale <= old * unit))
        self.assertTrue(np.any(new * scale < old * unit))
