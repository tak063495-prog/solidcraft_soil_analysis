"""Independent tests of the simultaneous travel-difference bounds."""

import unittest
from fractions import Fraction
from itertools import product

import numpy as np
from normal_rational import split
from open_field import (
    HERE,
    SCALE,
    UNIT,
    digest,
    load,
    magnitude,
    restrict,
    strict_open,
    term,
)


def duration(a, b):
    if min(a, b) >= 0:
        return Fraction(1)
    if max(a, b) <= 0:
        return Fraction(0)
    return Fraction(max(a, b), abs(a - b))


class OpenFieldTests(unittest.TestCase):
    def test_restrict_mixed_sign(self):
        values = np.random.default_rng(451).integers(
            -(1 << 40), 1 << 40, size=(2, 4, 3, 15), dtype=np.int64
        )
        small = restrict(values, 2)
        expected = []
        for face in values:
            for a in split():
                for b in split():
                    expected.append(((face.astype(object) @ a.T) // 16 @ b.T) // 16)
        np.testing.assert_array_equal(small, expected)
        values.flat[0] = 2**40 + 1
        with self.assertRaisesRegex(ValueError, "range"):
            restrict(values, 3)

    def test_zero_gap_vertex_is_not_strictly_separated(self):
        p = np.full((2, 15), -8, dtype=object)
        p[:, 1] = 0
        self.assertTrue(strict_open(p))
        p[1, 4] = 0
        self.assertFalse(strict_open(p))

    def test_known_and_perturbed_zero_crossings(self):
        rng = np.random.default_rng(150)
        points = list(product((-8, -1, 0, 2, 10), repeat=4))
        x, y, z, w = np.array(points).T
        start = np.zeros((len(points), 2, 3, 15), dtype=np.int64)
        end = start.copy()
        for row, a, b in ((start, x, y), (end, z, w)):
            row[:, 0, 2] = a[:, None]
            row[:, 1, 2] = b[:, None]
            row[:, :, :2] = rng.integers(-450, 451, (len(points), 2, 2, 1))
        for width in (0, 1, 7):
            bound = term(start, end, 0, 1, width)
            np.testing.assert_array_equal(term(start, end, 1, 0, width), bound)
            for i in range(len(points)):
                actual = []
                for k in (0, 1):
                    a, b = (
                        v[i, k, :, 0] + rng.integers(0, width + 1, 3)
                        for v in (start, end)
                    )
                    f = duration(int(a[2]), int(b[2]))
                    actual.append([f * int(b[j] - a[j]) for j in (0, 1)])
                for j in (0, 1):
                    self.assertLessEqual(
                        abs(actual[0][j] - actual[1][j]), int(bound[i, j])
                    )

    def test_crossing_slope_localization_and_order(self):
        start = np.zeros((2, 2, 3, 15), dtype=np.int64)
        end = start.copy()
        start[:, 0, 2] = 500000
        end[:, 0, 2] = -500000
        start[:, 1, 2] = 500001
        end[:, 1, 2] = -499999
        end[:, :, 0] = 1000000
        result = term(start, end, 0, 1, 0)
        self.assertTrue((result[:, 0] >= 1).all())
        self.assertTrue((result[:, 0] <= 2).all())
        self.assertEqual(result[:, 1].sum(), 0)
        # A large difference in motion on open cells contributes nothing.
        start[:, :, 2] = -1
        end[:, 1, 0] = 0
        np.testing.assert_array_equal(term(start, end, 0, 1, 0), 0)

    def test_exact_norm_and_reference(self):
        upper = np.array([[3 * SCALE, 4 * SCALE], [0, 0]], dtype=np.int64)
        r = magnitude(upper, [[5 * UNIT, 10 * UNIT], [-1, 1]])
        self.assertEqual(r["relative_l2_upper_ppb"], 707106782)
        self.assertEqual(r["pointwise_upper_1e-15_m"], 5 * 10**15)
        self.assertIsNone(magnitude(upper, [[-1, 1], [-1, 1]])["relative_l2_upper_ppb"])

    def test_archive_has_both_unresolved_and_refined_enclosures(self):
        root = HERE / "contact-travel"
        for depth in (4, 6):
            record = load(root / f"open-field-{depth}.json")
            self.assertIsNone(record["full_history_relative_upper"])
            for key, value in record["inputs"].items():
                file = root / f"travel-{key}-9.json"
                self.assertEqual(digest(file), value)
                for info in load(file)["sides"].values():
                    self.assertEqual(info["fully_open"], 1045)
                    self.assertEqual(info["anchors"], 130)
            for side in ("plus", "minus"):
                for pair in record["sides"][side]["pairs"].values():
                    self.assertEqual(
                        [(v["first"], v["last"]) for v in pair],
                        [(1050, 2002), (3614, 3705)],
                    )
                    for item in pair:
                        self.assertEqual(item["within_one_per_mille"], depth == 6)
                        self.assertEqual(
                            item["relative_l2_upper_ppb"] <= 10**6, depth == 6
                        )
