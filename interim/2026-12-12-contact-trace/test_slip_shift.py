"""Check signed travel enclosures without using either 3D trajectory."""

import itertools
import unittest
from fractions import Fraction

import numpy as np
from slip_shift import (
    SCALE,
    advance,
    integrated,
    intersect,
    jump,
    minus,
    shift,
    signed_fraction,
)


def closed(a, b):
    if min(a, b) >= 0:
        return Fraction(1)
    if max(a, b) <= 0:
        return Fraction()
    return Fraction(max(a, b), abs(a - b))


class SignedTravel(unittest.TestCase):
    def test_all_endpoint_signs_and_crossing_times(self):
        samples = list(itertools.product(range(-4, 5), repeat=4))
        a = np.zeros((len(samples), 2, 3, 1), np.int64)
        b = a.copy()
        a[:, :, 2, 0], b[:, :, 2, 0] = (
            np.array(samples)[:, :2],
            np.array(samples)[:, 2:],
        )
        f, g, h = signed_fraction(a, b, 0)
        for k, (p, q, r, s) in enumerate(samples):
            u, v = closed(p, r), closed(q, s)
            for (lo, hi), x in zip((f, g, h), (u, v, u - v), strict=True):
                self.assertLessEqual(int(lo[k]), x * SCALE)
                self.assertGreaterEqual(int(hi[k]), x * SCALE)
            if p == q and r == s:
                self.assertEqual((h[0][k], h[1][k]), (0, 0))

    def test_polynomials_and_truncation_enclose_signed_motion(self):
        rng = np.random.default_rng(343)
        shape = (128, 2, 3, 15)
        width = 9

        def sample():
            values = rng.integers(-80000, 80001, size=shape[:3] + (1,))
            raw = values + rng.integers(-2300, 2300, size=shape)
            exact = raw + rng.integers(0, width + 1, size=shape)
            return raw, exact

        def check(box, values):
            for k in np.ndindex(values.shape):
                self.assertLessEqual(int(box[0][k]), values[k])
                self.assertGreaterEqual(int(box[1][k]), values[k])

        # Convex weights include vertices and interior evaluation.
        weights = rng.integers(0, 5, size=(128, 15))
        weights[:15] = np.eye(15, dtype=int)

        def evaluate(exact):
            total = (weights[:, None, None] * exact).sum(-1).astype(object)
            return (
                total
                * np.array([Fraction(1, int(n)) for n in weights.sum(1)])[:, None, None]
            )

        a, coeff = sample()
        old = evaluate(coeff)
        gap = jump(a, width)
        tbox = gap
        z = np.zeros((128, 2), dtype=np.int64)
        abox = z, z
        t = old[:, :, :2].copy()
        for _ in range(12):
            b, coeff = sample()
            new = evaluate(coeff)
            f = np.array(
                [
                    [closed(p, q) for p, q in zip(u, v, strict=True)]
                    for u, v in zip(old[:, :, 2], new[:, :, 2], strict=True)
                ]
            )
            delta = f[:, :, None] * (new - old)[:, :, :2]
            t += delta
            offset = t - new[:, :, :2]
            tbox, abox, v = shift(a, b, width, tbox, abox)
            check(tbox, t[:, 0] - t[:, 1])
            check(abox, offset[:, 0] - offset[:, 1])
            check((-v, v), delta[:, 0] - delta[:, 1])
            old, a = new, b

    def test_zero_closure_and_constant_offset(self):
        start = np.array([[420, -200, 30], [11, 88, 20]], dtype=np.int64)[
            None, :, :, None
        ]
        end = -start
        z = np.zeros((1, 2), dtype=np.int64)
        t, a, v = shift(start, end, 0, jump(start, 0), (z, z))
        np.testing.assert_array_equal(t[0], z)
        np.testing.assert_array_equal(t[1], z)
        np.testing.assert_array_equal(v, abs(jump(start, 0)[0]))
        closed_path = start.copy()
        closed_path[:, :, 0] += 10
        original = jump(start, 0)
        _, a, delta = shift(start, closed_path, 0, original, (z, z))
        np.testing.assert_array_equal(a[0], z)
        np.testing.assert_array_equal(delta, z)
        with self.assertRaisesRegex(ValueError, "empty"):
            intersect(original, minus((z, z), original))
        with self.assertRaisesRegex(ValueError, "travel difference"):
            advance(
                start,
                closed_path,
                0,
                (np.zeros(1, np.int64),) * 4,
                signed_travel_bound=z - 1,
            )

    def test_signed_mean_is_not_the_sum_of_magnitudes(self):
        x = np.array([[101, -27], [-101, 27]], dtype=np.int64)
        q = np.array([1, 2], dtype=np.int64)
        self.assertEqual(integrated((x, x), q), 3)
        x[0, 0] += 3
        x[0, 1] += 4
        self.assertEqual(integrated((x, x), q), 8)
