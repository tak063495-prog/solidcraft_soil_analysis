"""Independent geometric and integer checks on the C-02 continuous slip bounds."""

import math
import unittest
from fractions import Fraction

import numpy as np
from slip_combined import OUT, M, N, aggregate, history, load
from slip_disk import PART, U, V, disk, fraction, lower_bounds, update
from slip_onset_view import PAGE, THRESHOLD, relative, render, series
from slip_shear import transport


def duration(p, q):
    if min(p, q) >= 0:
        return Fraction(1)
    if max(p, q) <= 0:
        return Fraction(0)
    return Fraction(max(p, q), abs(p - q))


def project(s, c, r):
    norm = math.dist(s, c)
    return s if norm <= r else c + (s - c) * (r / norm)


class SlipDisk(unittest.TestCase):
    def test_new_intervals_and_precision_of_displayed_threshold(self):
        self.assertEqual(PAGE.read_bytes(), render())
        self.assertIsNone(relative(1, 0))
        self.assertEqual(relative(1, 10**6), THRESHOLD)
        self.assertEqual(relative(10**12 + 1, 10**18), THRESHOLD + 1)
        for side, rows in series().items():
            blocks = (
                ((922, 943), (918, 940)) if side == "plus" else ((920, 937), (917, 935))
            )
            for j, (first, last) in enumerate(blocks):
                ids = [
                    i
                    for i, row in enumerate(rows, 1)
                    if (row[2 + j] is None or row[2 + j] > THRESHOLD)
                    and row[4 + j] is not None
                    and row[4 + j] <= THRESHOLD
                ]
                self.assertEqual(ids, list(range(first, last + 1)))
                self.assertTrue(all(row[2 + j] is None for row in rows[:829]))

    def test_duration_rounds_out_and_is_monotone(self):
        coords = np.arange(-12, 13, dtype=np.int64)
        a, b = np.meshgrid(coords, coords)
        low, high = [fraction(a, b, up) for up in (False, True)]
        for i, j in np.ndindex(a.shape):
            exact = duration(int(a[i, j]), int(b[i, j])) * PART
            self.assertEqual(low[i, j], math.floor(exact))
            self.assertEqual(high[i, j], math.ceil(exact))
        for values in (low, high):
            for axis in (0, 1):
                self.assertTrue((np.diff(values, axis=axis) >= 0).all())
        with self.assertRaisesRegex(ValueError, "unsafe gap"):
            fraction(a, b + (1 << 39), True)

    def test_projection_at_corners_and_interior(self):
        rng = np.random.default_rng(732)
        shape = (400, 2)
        left = rng.integers(-3000, 3000, shape)
        right = left + rng.integers(0, 1200, shape)
        first = rng.integers(-3000, 3000, shape)
        last = first + rng.integers(0, 1200, shape)
        small = rng.integers(0, 4000, (len(left), 1))
        large = small + rng.integers(0, 1200, small.shape)
        low, high = disk(left, right, first, last, small, large)
        for i in range(len(left)):
            for f in (np.zeros(5), np.ones(5), *rng.random((6, 5))):
                s = left[i] + f[:2] * (right[i] - left[i])
                c = first[i] + f[2:4] * (last[i] - first[i])
                r = small[i, 0] + f[4] * (large[i, 0] - small[i, 0])
                value = project(s, c, r)
                self.assertTrue(
                    (value >= low[i] - 1e-9).all() and (value <= high[i] + 1e-9).all()
                )
        with self.assertRaisesRegex(ValueError, "empty projection"):
            disk(right, left, first, last, small, large)

    def test_variable_partitions_open_reclose_and_reverse(self):
        base = np.zeros((1, 2), dtype=np.int64)
        state = (base,) * 6
        prev = np.zeros((1, 3, 15), dtype=np.int64)
        slip = np.zeros(2)
        travel = np.zeros(2)
        source = np.zeros(3)
        # Exercise crossings at either endpoint and strictly inside a step.
        path = [
            (300, 180, 500),
            (3400, 100, 130),
            (300, 450, -201),
            (310, 160, 0),
            (420, 220, 0),
            (4000000, 25000, 32000),
            (-8000, 30, -2000),
            (5050, -8800, 7500),
            (-700000, 900000, 16000),
        ]
        for xyz in path:
            target = np.array(xyz, dtype=np.int64)
            b = np.tile(target[None, :, None], (1, 1, 15))
            state = update(prev, b, 0, state)
            n = max(1, math.ceil(math.dist(source, target) * 20000 / V))
            for j in range(n):
                old = source + (target - source) * j / n
                now = source + (target - source) * (j + 1) / n
                p, q = old[2], now[2]
                ratio = (
                    1
                    if min(p, q) >= 0
                    else (0 if max(p, q) <= 0 else max(p, q) / abs(p - q))
                )
                travel += ratio * (now - old)[:2]
                slip = project(slip, travel, 1.5 * max(q, 0))
            for k, v in enumerate((travel, travel - target[:2], slip)):
                self.assertTrue(np.all(v >= state[2 * k][0] - 1e-7))
                self.assertTrue(np.all(v <= state[2 * k + 1][0] + 1e-7))
            source, prev = target, b

    def test_field_does_not_cancel_with_opposite_slip(self):
        values = np.array([[3, 4], [-3, -4]], dtype=np.int64)
        self.assertEqual(lower_bounds(values, values), (5 * (U // V), 0))
        self.assertEqual(lower_bounds(values - 5, values + 5), (0, 0))
        with self.assertRaisesRegex(ValueError, "invalid slip intervals"):
            lower_bounds(values + 1, values)
        large = values * (1 << 32)
        self.assertEqual(lower_bounds(large, large), (5 * (1 << 32) * (U // V), 0))
        stats = aggregate([(N, N, 1000, 0)])
        self.assertTrue(stats["field_pass"])
        self.assertIsNone(stats["signed_pass"])
        self.assertIsNone(stats["signed_upper_ppb"])
        self.assertFalse(aggregate([(N + 1, N, 1000, 1000)])["field_pass"])

    def test_stick_certificate_includes_substeps(self):
        unit = U // V
        t = np.array([[100, 0, 100], [190, 0, 100]], dtype=np.int64) * unit
        fields = np.repeat(t[:, :, None], 15, axis=2)
        previous = fields.copy()
        previous[:, 0] = 0
        zero = np.zeros((2, 2), dtype=np.int64)
        a, b, still = transport(
            previous, fields, 0, zero, zero, np.zeros(2, dtype=bool)
        )
        self.assertEqual(still.tolist(), [True, False])
        np.testing.assert_array_equal(a[0], zero[0])
        np.testing.assert_array_equal(b[0], zero[0])
        self.assertTrue(a[1, 0] <= 40 <= b[1, 0])
        with self.assertRaisesRegex(ValueError, "requires closed"):
            transport(previous, -fields, 0, zero, zero, still)

    def test_archive_decisions_keep_distinct_fields_and_signed_means(self):
        summary, rows = history()
        self.assertEqual(summary, load(OUT))
        self.assertFalse(summary["continuum_equilibrium_certified"])
        self.assertIsNone(summary["absolute_error_upper"])
        self.assertEqual(N // M, 16)
        for side, old, new, upper, count in (
            ("plus", 2212, 2234, 465766, 2492),
            ("minus", 2085, 2103, 516452, 2450),
        ):
            cases = summary["sides"][side]
            self.assertEqual(cases["all"]["previous"]["field_bounded"], old)
            result = cases["all"]["combined"]
            self.assertEqual(result["field_bounded"], new)
            self.assertEqual(result["field_upper_ppb"], upper)
            self.assertEqual(result["signed_bounded"], count)
            self.assertTrue(all(not any(row) for row in rows[side][:829]))
            self.assertTrue(all(x[2] > 0 for x in rows[side][829:]))
            self.assertEqual(result["signed_positive"], 3258)
            for group in cases.values():
                before, after = group["previous"], group["combined"]
                for k in ("field", "signed"):
                    self.assertGreaterEqual(
                        after[k + "_bounded"], before[k + "_bounded"]
                    )
                    if before[k + "_positive"]:
                        self.assertLessEqual(
                            after[k + "_upper_ppb"], before[k + "_upper_ppb"]
                        )
