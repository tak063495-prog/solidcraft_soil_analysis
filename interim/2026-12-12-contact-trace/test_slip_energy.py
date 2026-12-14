"""Check the integral bound against degree-four evaluation and the stored replay."""

import math
import unittest

import numpy as np
from energy_report import OUT, PAGE, compare, load, render
from normal_rational import CHILDREN, POWERS
from slip_energy import energy, energy_bounds, restrict, root


def weights(point):
    a, b, c = point
    return np.array(
        [
            math.comb(4, i) * math.comb(4 - i, j) * a**i * b**j * c**k
            for i, j, k in POWERS
        ]
    )


class EnergyTests(unittest.TestCase):
    def test_convex_upper_polynomial_and_restriction(self):
        rng = np.random.default_rng(3405)
        raw = rng.integers(-200000, 200000, (16, 2, 3, 15))
        cap = energy(raw, 4)
        children = restrict(cap, 1).reshape(16, 4, 15)
        for j, vertices in enumerate(CHILDREN):
            for _ in range(32):
                x = rng.dirichlet([1, 1, 1])
                y = x @ np.array(vertices) / 2
                target = cap @ weights(y)
                child = children[:, j] @ weights(x)
                self.assertTrue(np.all(child >= target - 0.001))
                self.assertTrue(np.all(child <= target + 1.001))
                exact = (raw + 4 * rng.random(raw.shape)) @ weights(y)
                diff = exact[:, 0] - exact[:, 1]
                observed = (
                    np.linalg.norm(diff[:, :2], axis=1) + 1.5 * abs(diff[:, 2])
                ) ** 2
                self.assertTrue(np.all(observed <= target))
        self.assertTrue(np.all(children.mean(axis=(1, 2)) >= cap.mean(1) - 1e-3))

    def test_integer_roots_and_mean_are_not_pointwise(self):
        k = 2**28 + 1
        v = root(np.array([0, 1, 2, k * k - 1, k * k, k * k + 1], np.int64))
        np.testing.assert_array_equal(v, [0, 1, 2, k, k, k + 1])
        c = np.zeros((2, 15), np.int64)
        c[0, 0] = 225
        rms, pointwise = energy_bounds(c, np.array([1, 2]), np.array([1, 2]))
        np.testing.assert_array_equal(rms, [5, 4])
        np.testing.assert_array_equal(pointwise, [17, 4])
        with self.assertRaisesRegex(ValueError, "unsafe"):
            restrict(c - 1, 1)
        with self.assertRaisesRegex(ValueError, "unsafe"):
            root(np.array([2**58], np.int64))

    def test_report_and_visible_range(self):
        report, series = compare()
        self.assertEqual(report, load(OUT))
        self.assertFalse(report["continuum_equilibrium_certified"])
        self.assertEqual(render(report, series), PAGE.read_bytes())
        for side, num, all_steps, left in [
            ("plus", 513, 3176, 3413),
            ("minus", 504, 3169, 3404),
        ]:
            r = report["sides"][side]
            self.assertEqual(r["pending_reload"], [[left, 3471]])
            self.assertEqual(r["groups"]["reload"]["field_bounded"], num)
            self.assertEqual(r["groups"]["all"]["field_bounded"], all_steps)
            rows = series[side]
            self.assertEqual([n for n, _, _ in rows], list(range(3393, 3486)))
            for i, a, b in rows:
                self.assertTrue(800000 <= b <= a <= 1300000)
                self.assertEqual(b > 10**6, left <= i <= 3471)
