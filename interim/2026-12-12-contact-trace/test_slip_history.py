"""Exercise enclosure arithmetic against independent point-by-point returns."""

import math
import unittest
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from normal_rational import split
from slip_history import (
    SINGLE,
    UNIT,
    U,
    advance,
    counts,
    outer,
    ref_lower,
    run,
    spatial,
    stats,
    subdivide,
)


def point(old, new, e, t):
    # Use the original displacement-space definition, in units of 2^-40 m.
    diff = new - old
    count = max(1, math.ceil(math.dist(old, new) * 20000 / U))
    for k in range(count):
        a = old[2] + diff[2] * k / count
        b = old[2] + diff[2] * (k + 1) / count
        f = 1 if min(a, b) >= 0 else 0 if max(a, b) <= 0 else max(a, b) / abs(b - a)
        increment = diff[:2] * (f / count)
        trial = e + increment
        t = t + increment
        norm = math.hypot(*trial)
        radius = 1.5 * max(0, b)
        e = trial if norm <= radius else trial * (radius / norm)
    return e, t


class HistoryTests(unittest.TestCase):
    def test_counts_boundary_and_intervals(self):
        x = np.zeros((7, 2, 3, 15), dtype=np.int64)
        y = x.copy()
        y[:, :, 0] = np.array(
            [0, SINGLE, SINGLE + 1, 2 * SINGLE, 2 * SINGLE + 1, 1 << 35, 0]
        )[:, None, None]
        y[-1, 1, 0] = SINGLE + 1
        a, b = counts(x, y, 0)
        np.testing.assert_array_equal(
            a, [True, True, False, False, False, False, False]
        )
        np.testing.assert_array_equal(
            b, [False, False, True, True, False, False, False]
        )
        a, b = counts(x, y, 3)
        self.assertFalse(a[1] or b[2] or b[3] or a[6] or b[6])

    def test_outer_rounds_up_even_after_binary64_rounds_down(self):
        x = np.array([0, 3, (1 << 29) - 1, 1 << 29], dtype=np.int64)
        y = np.array([0, 4, 1, 1], dtype=np.int64)
        np.testing.assert_array_equal(outer(x, y), [0, 5, 1 << 29, (1 << 29) + 1])
        large = np.repeat((1 << 30) - 1, 33).astype(np.int64)
        self.assertEqual(spatial(large), 33 * ((1 << 30) - 1) ** 2)
        with self.assertRaisesRegex(ValueError, "unsafe"):
            outer(x * 2, y)
        with self.assertRaisesRegex(ValueError, "unsafe"):
            spatial(-x)

    def test_restriction_on_both_faces(self):
        rng = np.random.default_rng(429)
        start = rng.integers(-(1 << 37), 1 << 37, size=(2, 2, 3, 15), dtype=np.int64)
        exact = [face.astype(object) @ m.T // 16 for face in start for m in split()]
        np.testing.assert_array_equal(subdivide(start, 1), exact)
        start.flat[-1] = 1 << 39
        with self.assertRaises(ValueError):
            subdivide(start, 2)

    def test_radial_projection_with_center_and_radius_changes(self):
        # Exact rational points on the unit circle and arbitrary rational trial lengths.
        rng = np.random.default_rng(481)

        def candidate():
            u, v, k, r, x, y = map(int, rng.integers(1, 99, size=6))
            norm = u * u + v * v
            direction = (Fraction(u * u - v * v, norm), Fraction(2 * u * v, norm))
            old = [c - k * d for c, d in zip((x, y), direction)]
            new = [c - min(k, r) * d for c, d in zip((x, y), direction)]
            return old, new, (x, y), r

        for _ in range(500):
            a, b = candidate(), candidate()

            def sq(i, a=a, b=b):
                return sum((x - y) ** 2 for x, y in zip(a[i], b[i]))

            remaining = sq(1) - sq(0) - sq(2) - (a[3] - b[3]) ** 2
            self.assertLessEqual(max(0, remaining) ** 2, 4 * sq(2) * (a[3] - b[3]) ** 2)

    def test_non_collinear_walks_unequal_partitions_and_crossings(self):
        rng = np.random.default_rng(3472)
        cells = 80
        old = np.zeros((cells, 2, 3), dtype=np.int64)
        e = np.zeros((cells, 2, 2))
        t = e.copy()
        width = 7

        def cell(values):
            lower = values - rng.integers(0, width + 1, size=values.shape)
            return np.repeat(lower[:, :, :, None], 15, axis=3)

        start = cell(old)
        state = [np.zeros(cells, dtype=np.int64) for _ in range(4)]
        seen = 0
        for k in range(35):
            update = rng.integers(-45000000, 45000000, size=(cells, 1, 3))
            new = old + update + rng.integers(-50000, 50001, size=old.shape)
            new[:10, :, 2] = np.array([0, 20000000, 35000000, -10000000, 20000000])[
                k % 5
            ]
            new[10:20, 0] = old[10:20, 0] + [SINGLE - 60, 0, 0]
            new[10:20, 1] = old[10:20, 1] + [SINGLE + 70, 0, 0]
            new[20:25, :, 2] = (-1) ** k * 75000000
            end = cell(new)
            state, ambiguous = advance(start, end, width, state)
            seen += ambiguous
            for i, j in np.ndindex(cells, 2):
                e[i, j], t[i, j] = point(old[i, j], new[i, j], e[i, j], t[i, j])
            for bound, actual in zip(
                state, (t, e, t - new[:, :, :2], new[:, :, :2] - e), strict=True
            ):
                norms = np.linalg.norm(actual[:, 0] - actual[:, 1], axis=1)
                self.assertTrue(np.all(norms <= bound + 1e-5), k)
            old, start = new, end
        self.assertGreater(seen, 0)

    def test_signed_lower_and_equality(self):
        coeff = np.zeros((2, 3, 15), dtype=object)
        coeff[0, 2] = 2
        coeff[1, 2] = -4
        self.assertEqual(
            ref_lower(
                [[3 * UNIT, 4 * UNIT], [-6 * UNIT, -4 * UNIT]], (coeff, 2, "mixed")
            ),
            5 * U - 3 * U // 4,
        )
        with self.assertRaisesRegex(ValueError, "integral"):
            ref_lower([[1, 0], [0, 0]], (coeff, 2, "mixed"))
        for value in (0, 1, 2):
            result = stats([(4 * value**2, 4 * value, 1000, 0)], [0], 4)
            self.assertEqual(result["within_one_per_mille"], value <= 1)
            self.assertEqual(result["signed_within_one_per_mille"], value <= 1)
        empty = stats([(0, 0, 0, 0)], [0], 4)
        self.assertIsNone(empty["relative_upper_ppb"])
        self.assertIsNone(empty["signed_within_one_per_mille"])

    def test_stop_and_overwrite_protection(self):
        with TemporaryDirectory() as folder:
            base = Path(folder)
            target = base / "rows.json"
            (base / "stop").touch()
            with self.assertRaises(InterruptedError):
                run(base, base, 6, False, target)
            target.with_suffix(".csv").touch()
            with self.assertRaises(ValueError):
                run(base, base, 6, False, target)
            self.assertFalse(target.exists())


if __name__ == "__main__":
    unittest.main()
