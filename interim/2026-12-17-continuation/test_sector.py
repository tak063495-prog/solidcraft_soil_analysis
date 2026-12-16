"""Independent checks of time-local direction and simultaneous load bounds."""

import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-12-contact-trace"))
from sliding_transport import B, rates, sector, turn_bounds
from transport_response import directional_bound, disk_support, joint_bound


class Progressive(unittest.TestCase):
    def test_turning_with_uncertainty(self):
        rng = np.random.default_rng(869)
        data = np.array(
            [
                [30, 40, 40],
                [32, 43, 39],
                [36, 48, 38],
                [42, 52, 37],
                [45, 56, 36],
                [48, 61, 35],
            ]
        )
        scale = 10**10
        Q = np.tile((data.astype(object) * scale)[:, :, None], (1, 1, 15))
        Q += rng.integers(-scale // 20, scale // 20, size=Q.shape).astype(object)
        err = np.arange(15, dtype=object) * (scale // 300)
        lo, hi, *_ = sector(Q, err)
        low = 3 * (Q[1:, 2] - err).min(axis=1)
        l, h = turn_bounds(Q, err, lo, hi, low, hull=True)
        self.assertTrue(lo <= l <= h <= hi)
        bounds = rates(Q, err, local=True)
        self.assertTrue(np.all(bounds <= rates(Q, err)))
        self.assertTrue(np.any(bounds < rates(Q, err)))
        for _ in range(120):
            weights = rng.dirichlet(np.ones(15))
            history = (
                Q.astype(float) + rng.uniform(-1, 1, size=Q.shape) * err.astype(float)
            ) @ weights
            slip = np.zeros(2)
            gains = []
            for x, y, p in history[1:]:
                z = np.array([x, y]) - slip
                e = z / np.linalg.norm(z)
                self.assertTrue(l <= B * e[1] / e[0] <= h)
                if np.linalg.norm(z) <= 1.5 * p:
                    gains.append(np.zeros((2, 3)))
                    continue
                D = 1.5 * p / np.linalg.norm(z) * (np.eye(2) - np.outer(e, e))
                gains = [D @ g for g in gains]
                gains.append(np.column_stack((np.eye(2) - D, -e)))
                slip = np.array([x, y]) - 1.5 * p * e
            for gain, v in zip(gains[:-1], bounds, strict=True):
                self.assertLessEqual(np.linalg.norm(gain[:, :2], 2), v / B + 1.0e-14)
                self.assertLessEqual(np.linalg.norm(gain[:, 2]), v / B + 1.0e-14)

    def test_axis_and_corner(self):
        self.assertEqual(disk_support(3, 4, 6, 8, 10), 50)
        self.assertEqual(disk_support(3, 4, 10, 10, 10), 50)
        self.assertEqual(disk_support(1, 2, 6, 9, 10), 23)
        self.assertEqual(disk_support(1, 2, 8, 6, 10), 20)
        self.assertEqual(disk_support(2, 1, 6, 8, 10), 20)
        with self.assertRaises(ValueError):
            disk_support(-1, 2, 3, 4, 5)

    def test_integer_domain(self):
        rng = np.random.default_rng(868)
        for _ in range(100):
            c, d, a, b, r = map(int, rng.integers(0, 23, 5))
            bound = disk_support(c, d, a, b, r)
            points = [
                c * i + d * j
                for i in range(a + 1)
                for j in range(b + 1)
                if i * i + j * j <= r * r
            ]
            self.assertTrue(max(points) <= bound <= c * a + d * b)

    def test_nested_frame(self):
        n = 4
        rng = np.random.default_rng(869)
        for _ in range(5):
            old = np.full(n, 100000, object)
            base = np.full(n, 100, object)
            ops = rng.integers(0, B // 4, (9, n, n)).astype(object)
            ops[0] = np.ones((n, n), object)
            prior, ball, _ = directional_bound(old, base, ops, 1, B // 10)
            refined, new, _ = joint_bound(old, base, ops, 1, B // 10)
            self.assertTrue(np.all((0 <= refined) & (refined <= prior)))
            self.assertTrue(np.all((0 <= new) & (new <= ball)))
