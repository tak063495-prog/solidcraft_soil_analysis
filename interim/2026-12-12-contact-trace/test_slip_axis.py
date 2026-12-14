"""Verify the rotated reference intervals independently of the displacement replay."""

import unittest

import numpy as np
from axis_report import FIRST, LAST, STOP, merge, verdict
from slip_axis import D, V, X, Y, elastic, reset, rotate


class AxisTests(unittest.TestCase):
    def test_orthogonal_rotation_before_rounding(self):
        self.assertEqual(X**2 + Y**2, D**2)
        rng = np.random.default_rng(1050)
        p = rng.integers(-(10**8), 10**8, (2, 3, 15)).astype(object)
        for den in (V, 2**41, 7 * V):
            a, b, c = p.transpose(1, 0, 2)
            exact = np.stack([X * a + Y * b, X * b - Y * a, D * c], axis=1)
            np.testing.assert_array_equal(
                exact[:, 0] ** 2 + exact[:, 1] ** 2, D**2 * (a**2 + b**2)
            )
            got = rotate(p, den).astype(object)
            gap = exact * V - got * den * D
            self.assertGreaterEqual(gap.min(), 0)
            self.assertLess(gap.max(), den * D)
        with self.assertRaisesRegex(ValueError, "rotation input"):
            rotate(p.astype(np.int64), V)

    def test_projection_of_a_random_trajectory(self):
        rng = np.random.default_rng(2013)
        n = 90
        old = np.zeros((n, 3, 15), np.int64)
        old[:, 2] = 19000
        previous = np.zeros((n, 2))
        lo = hi = previous.astype(np.int64)
        weights = rng.dirichlet(np.ones(15), size=n)
        for _ in range(24):
            center = rng.integers(-70000, 70000, (n, 2, 1))
            new = old.copy()
            new[:, :2] += center + rng.integers(-200, 200, (n, 2, 15))
            new[:, 2] = rng.integers(0, 40000, (n, 1)) + rng.integers(0, 16, (n, 15))
            lo, hi = elastic(old, new, 0, lo, hi)
            trial = previous + np.einsum("ijk,ik->ij", new[:, :2] - old[:, :2], weights)
            radius = 1.5 * (new[:, 2] * weights).sum(1)
            previous = (
                trial * np.minimum(1, radius / np.linalg.norm(trial, axis=1))[:, None]
            )
            self.assertTrue(
                np.all(previous >= lo - 1e-9) and np.all(previous <= hi + 1e-9)
            )
            old = new

    def test_reject_open_and_uncertain_material_count(self):
        a = np.zeros((1, 3, 15), np.int64)
        b = a.copy()
        z = np.zeros((1, 2), np.int64)
        b[:, 2] = -1
        with self.assertRaisesRegex(ValueError, "open contact"):
            elastic(a, b, 1, z, z)
        with self.assertRaisesRegex(ValueError, "strictly open"):
            reset(b, z, z, 1)
        b[:, 2] = -2
        state = reset(b, z, z, 1)
        np.testing.assert_array_equal(state[-2], z)
        b[:, 2] = V // 20000 + 1
        with self.assertRaisesRegex(ValueError, "multiple"):
            elastic(a, b, 0, z, z)

    def test_merge_preserves_the_numerator_and_previous_floors(self):
        a = [(700, 16, 4, 1)] * STOP
        b = [["plus", str(i), "3", "2"] for i in range(FIRST, LAST + 1)]
        result = merge(a, "plus", b)
        self.assertEqual(result[FIRST - 1], (700, 16, 4, 2))
        self.assertEqual(result[LAST - 1], (700, 16, 4, 2))
        self.assertEqual(result[LAST], a[LAST])
        self.assertEqual(result[FIRST - 2], a[FIRST - 2])
        with self.assertRaisesRegex(ValueError, "misaligned"):
            merge(a, "minus", b)
        b[0][3] = "4"
        with self.assertRaisesRegex(ValueError, "floors"):
            merge(a, "plus", b)
        self.assertFalse(verdict(None))
        self.assertTrue(verdict(10**6))
        self.assertFalse(verdict(10**6 + 1))


class StoredAxisTests(unittest.TestCase):
    def test_same_tolerance_and_full_history(self):
        from axis_report import OUT, compare, load
        from shift_view import REVERSAL, render

        report, series = compare()
        self.assertEqual(load(OUT), report)
        self.assertIsNone(report["absolute_error_upper"])
        self.assertFalse(report["continuum_equilibrium_certified"])
        for key, field, signed, gains in (
            ("plus", 3154, 3239, [2791, 3404]),
            ("minus", 3145, 3240, [2788, 3392]),
        ):
            row = report["sides"][key]
            all_steps = row["groups"]["all"]
            self.assertEqual(all_steps["field_bounded"], field)
            self.assertEqual(all_steps["signed_bounded"], signed)
            self.assertEqual(all_steps["signed_positive"], 3327)
            self.assertEqual(row["new_denominators_signed"], [[3189, 3257]])
            self.assertEqual(row["gains_field"], [gains])
            self.assertEqual(row["groups"]["stage_4"]["field_bounded"], 1024)
            for i, r in enumerate(series[key], 1):
                if i < FIRST or i > LAST:
                    self.assertEqual(r[2:4], r[4:6])
                    self.assertEqual(r[6:8], r[8:])
                for j in (0, 1):
                    if r[j + 2] is not None:
                        self.assertLessEqual(r[j + 4], r[j + 2])
                    self.assertGreaterEqual(r[j + 8], r[j + 6])
                    self.assertEqual(r[j + 4] is None, i <= 829)
        self.assertEqual(REVERSAL.read_bytes(), render(reversal=True))
