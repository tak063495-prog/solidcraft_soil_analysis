"""Independent checks of the sliding-direction carry estimate."""

import unittest
from fractions import Fraction

import numpy as np
from direction_bound import (
    ARCHIVE,
    BITS,
    OUT,
    attenuate,
    digest,
    load,
    local,
    output,
    source,
)


def points(values):
    return np.repeat(np.array(values, object)[:, :, None], 15, axis=2)


class DirectionBound(unittest.TestCase):
    def test_progression(self):
        # Tangential increments of length 5. Min radius 147 and maximum
        # decrease 1.5. Upper numerator uses isqrt(25)+1 for the length.
        q = points([[100, 110, 100], [103, 114, 99], [106, 118, 98]])
        zero = np.zeros(15, object)
        r = local(q, zero)
        self.assertLess(Fraction(23, 294), Fraction(r, BITS))
        self.assertEqual(r, (27 * BITS + 293) // 294)
        self.assertIsNone(local(q, np.full(15, 1, object)))
        self.assertIsNone(local(q[::-1], zero))
        q[2, 1, 8] = 109
        self.assertIsNone(local(q, zero))
        q[2, 2, 9] = 0
        with self.assertRaises(ValueError):
            local(q, zero)

    def test_future_onset_is_not_old_slip(self):
        q = points([[1, 2, 30], [3, 4, 30], [101, 88, 30]])
        self.assertEqual(local(q, np.zeros(15, object)), 0)

    def test_turning_disk(self):
        q = points([[90, 119, 100], [93, 123, 99], [96, 127, 98]])
        rate = local(q, np.zeros(15, object)) / BITS

        def update(t, p, s):
            z = t - s
            return t - z * min(1, 1.5 * p / np.linalg.norm(z))

        def advance(dx, dy, dp):
            s = update(np.array([93 + dx, 123 + dy]), 99 + dp, np.zeros(2))
            return update(np.array([96, 127]), 98, s)

        exact = advance(0, 0, 0)
        # Remain within the same bounds on length and radius change.
        for dx, dy, dp in ((0.1, 0, 0), (0, 0.1, 0), (0, 0, 0.1), (-0.1, -0.1, -0.1)):
            diff = np.linalg.norm(advance(dx, dy, dp) - exact)
            self.assertLessEqual(diff, rate * (np.hypot(dx, dy) + 1.5 * abs(dp)))

    def test_outward_rounding(self):
        f = np.arange(25).astype(object)
        a = attenuate(f, BITS // 2)
        np.testing.assert_array_equal(a, (f + 1) // 2)
        for wrong in (-1, BITS, 0.01):
            with self.assertRaises(ValueError):
                attenuate(f, wrong)
        with self.assertRaises(ValueError):
            attenuate(-f, 1)

    def test_archive(self):
        cert = load(OUT)
        self.assertEqual(cert["archive"], digest(output(834)))
        self.assertEqual(cert["archive"], ARCHIVE)
        self.assertEqual((cert["first"], cert["end"]), (830, 840))
        old = source()
        for side, item in cert["sides"].items():
            row = old["sides"][side]
            self.assertEqual(item["record"], row["record"])
            self.assertEqual(item["possible_cells"], 49)
            self.assertEqual(item["rate_ppb"], 13331148)
            self.assertEqual(
                item["incoming"],
                attenuate(np.array(row["outgoing"], object), item["rate_ppb"]).tolist(),
            )
            self.assertGreater(item["previous_upper"], 10**8)
            self.assertLessEqual(item["directional_upper"], 1817049)
