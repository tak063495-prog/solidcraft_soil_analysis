"""The slip support is a growing union, while compression is always rechecked."""

import unittest
from unittest.mock import patch

import chain_bounds
import numpy as np
from normal_rational import POWERS, split


def pair(a, b):
    p = np.zeros((2, 3, 15), object)
    p[:, 2] = 1000
    p[0, 0] = a
    p[1, 1] = b
    return p


IDS = np.array([range(15), range(10, 25)])


class GrowingSupport(unittest.TestCase):
    def test_subdivision_preserves_compression_certificate(self):
        # A positive z-error margin stays positive under any restriction.
        ops = split()
        self.assertEqual(ops.shape, (4, 15, 15))
        self.assertTrue(np.all(ops >= 0))
        self.assertTrue(np.all(ops.sum(axis=2) == 16))

    @patch.object(chain_bounds, "WEIGHT_DEPTH", 3)
    def test_revisit_covered_faces_without_losing_compression_check(self):
        region = chain_bounds.Support(IDS)
        region.include(pair(2000, 0), 1)
        self.assertEqual(len(region.cells), 64)
        self.assertIn((0, 0, 0), region._full)
        self.assertNotIn((1, 0, 0), region._full)
        old = region.weights.copy()
        with patch.object(chain_bounds, "split", side_effect=AssertionError("covered")):
            region.include(pair(-2000, 0), 1)
            region.include(pair(0, 0), 1)
            np.testing.assert_array_equal(old, region.weights)
            for p, d in ((pair(2000, 0), 10**20), (pair(2000, 0), 1)):
                if d == 1:
                    p[0, 2, 1] = 0
                with self.assertRaisesRegex(ValueError, "compression"):
                    region.include(p, d)
        region.include(pair(0, -2000), 1)
        self.assertEqual(len(region.cells), 128)
        self.assertIn((1, 0, 0), region._full)

    @patch.object(chain_bounds, "WEIGHT_DEPTH", 3)
    def test_growth_reversal_and_recontact_cross_shared_nodes(self):
        a = chain_bounds.Support(IDS)
        b = chain_bounds.Support(IDS, reuse=False)
        left = [300 + 500 * p[0] for p in POWERS]
        right = [300 + 500 * p[1] for p in POWERS]
        for count, p in enumerate(
            (
                pair(left, 0),
                pair(0, right),
                pair(right, left),
                pair(0, 0),
                pair(2000, right),
                pair(0, -2000),
            )
        ):
            for region in (a, b):
                region.include(p, 1)
            if count == 0:
                self.assertTrue(0 < len(a.cells) < 64)
                self.assertNotIn((0, 0, 0), a._full)
                self.assertTrue(a._full)
            self.assertEqual(a.cells, b.cells)
            np.testing.assert_array_equal(a.weights, b.weights)
            self.assertEqual(a.den, b.den)
            for face, level, index in a._full:
                width = 4 ** (3 - level)
                self.assertTrue(
                    all(
                        (face, k) in a.cells
                        for k in range(index * width, (index + 1) * width)
                    )
                )
        self.assertEqual(len(a.cells), 128)
        self.assertTrue(all((i, 0, 0) in a._full for i in (0, 1)))
        self.assertIsNone(b._full)
