"""Exercise the travel identity, Bernstein enclosures and signed-vector bounds."""

import shutil
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

import numpy as np
from contact_travel import UNIT, bound, build, integrate, intervals, step, windows
from normal_rational import POWERS


def path(x, y, gap):
    p = np.empty((2, 3, 15), dtype=object)
    p[:, 0] = x
    p[:, 1] = y
    p[:, 2] = -gap
    return p, 16, "open" if gap > 0 else "compression"


class TravelTests(unittest.TestCase):
    def test_uniform_closed_negative_components(self):
        a, b = path(1, 2, -1), path(-3, 5, 0)
        box, req = step(a, b)
        self.assertIsNone(req)
        np.testing.assert_array_equal(box, [[-UNIT // 4] * 2, [3 * UNIT // 16] * 2])
        np.testing.assert_array_equal(step(path(4, 3, 1), path(6, 5, 1))[0], 0)

    def test_ratio_near_zero(self):
        z = np.array([[-1, 1], [0, 0]], object)
        item = bound(z, [0.0, 0.0])
        self.assertIsNone(item["relative_upper_ppb"])
        self.assertIsNone(item["within_one_per_mille"])
        z[0] = [1000, 1001]
        self.assertTrue(bound(z, [1000 / UNIT, 0])["within_one_per_mille"])
        self.assertFalse(bound(z, [999 / UNIT, 0])["within_one_per_mille"])

    def test_transitions_only_and_all_samples(self):
        box = np.array([[[1, 2], [0, 1]]] * 4, object)
        flag = np.array([False, True, True, False])
        signed = np.zeros((4, 2))
        w = windows(box, flag, signed)
        self.assertEqual((w[0]["first"], w[0]["last"]), (2, 3))
        signed[2, 0] = 1e-16
        with self.assertRaisesRegex(ValueError, "signed slip"):
            windows(box, flag, signed)
        box[2, 1, 1] = 2
        with self.assertRaisesRegex(ValueError, "continuous slip"):
            windows(box, flag, signed)


@unittest.skipUnless(shutil.which("rustc"), "requires rustc")
class TravelIntegral(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.exe, _ = build(Path(temp.name))

    def test_release_preserves_only_closed_motion(self):
        # Completed travel (2,-1)/16 plus 1/4 of the next jump (4,8)/16.
        seq = [path(2, -1, -1), path(6, 7, 3), path(13, -6, 1)]
        sums, opened, changes, _ = integrate(self.exe, 2, seq, self.exe.parent / "stop")
        np.testing.assert_array_equal(opened, [False, True, True])
        self.assertEqual(changes, [2])
        for bounds, truth in zip(sums[-1], [3 * UNIT // 16, UNIT // 16], strict=True):
            self.assertLessEqual(bounds[0], truth)
            self.assertGreaterEqual(bounds[1], truth)
            self.assertLess(bounds[1] - bounds[0], UNIT // 10**8)
        np.testing.assert_array_equal(sums[1], sums[2])

    def test_duration_covariance_and_mixed_sign(self):
        # z is one barycentric coordinate. E[z]=1/3, E[z²]=1/6.
        z = np.array([i * UNIT // 4 for i, _, _ in POWERS], object)
        unit = np.full(15, UNIT, dtype=object)
        f = np.array([z, z - unit, z, -unit])
        g = np.array([2 * z - unit, 2 * z - unit, unit, -unit])
        # N=(1+z)/8, D=(1+z)/2, hence F=1/4.
        a = (unit + z) // 8
        h = np.array([a, -3 * a, z, -z])
        results = intervals(self.exe, [f, g, h, f[[1, 0, 2, 3]]], 5)
        for (box, _), values in zip(
            results,
            [(1, 6, -1, 3), (1, 4, -1, 4), (1, 12, -1, 12), (1, 6, -1, 3)],
            strict=True,
        ):
            for i, (u, v) in enumerate(zip(values[::2], values[1::2], strict=True)):
                self.assertLessEqual(Fraction(box[i, 0], UNIT), Fraction(u, v))
                self.assertGreaterEqual(Fraction(box[i, 1], UNIT), Fraction(u, v))
        np.testing.assert_array_equal(results[0][0], results[3][0])
        self.assertLess(results[0][0][0, 1] - results[0][0][0, 0], UNIT // 1000)

    def test_unknown_or_invalid_coefficients(self):
        with self.assertRaises(ValueError):
            intervals(self.exe, [np.zeros((3, 15), object)], 2)
        with self.assertRaises(ValueError):
            intervals(self.exe, [np.full((4, 15), UNIT + 1, object)], 2)
