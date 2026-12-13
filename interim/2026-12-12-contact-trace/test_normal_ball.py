import unittest

import numpy as np
from normal_ball import KN, directions, enclosure, local_test
from normal_correct import correct, upper_nm
from traction_rule import grid_rule


class LocalSecantTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ix = np.stack([np.arange(15), np.arange(10, 25)])
        cls.shape, cls.w = grid_rule(2, cls.ix)
        cls.gram = cls.shape.T @ (cls.w[:, None] * cls.shape)
        cls.jump = np.block([np.eye(25), -np.eye(25)])

    def test_faces(self):
        for sign in (-1, 0, 1):
            m, s, area = enclosure(np.full(25, sign * 1e-4), self.ix, 20.0, 3)
            np.testing.assert_allclose(m, self.gram * (sign < 0), rtol=0, atol=1e-14)
            np.testing.assert_allclose(s, self.gram * (sign == 0), rtol=0, atol=1e-14)
            self.assertEqual(area, float(sign == 0))
        with self.assertRaises(ValueError):
            enclosure(np.zeros(25), self.ix, -1.0, 2)

    def test_subdivision_shrinks_enclosure(self):
        rng = np.random.default_rng(52)
        start = rng.normal(size=25) * 1e-5
        current = enclosure(start, self.ix, 20.0, 2)
        for depth in (3, 4, 5):
            new = enclosure(start, self.ix, 20.0, depth)
            for diff in (
                new[0] - current[0],
                current[0] + current[1] - new[0] - new[1],
            ):
                self.assertGreaterEqual(np.linalg.eigvalsh(diff).min(), -1e-14)
            self.assertLessEqual(new[2], current[2])
            current = new

    def test_lower_for_arbitrary_secants(self):
        rng = np.random.default_rng(57)
        k = np.diag(rng.uniform(1e3, 1e4, size=50))
        b = self.jump
        basis, kb, db = directions(k, b, np.eye(50))
        for _ in range(8):
            start = rng.normal(size=25) * 1e-5
            delta = rng.normal(size=50)
            delta *= 19e-9 / np.linalg.norm(delta)
            # Q6 on depth 2 integrates every guaranteed closed cell exactly.
            full, uncertain, _ = enclosure(start, self.ix, 20.0, 2)
            before = self.shape @ start
            after = self.shape @ (start + b @ delta)
            diff = self.shape.T @ (
                self.w * (np.minimum(after, 0) - np.minimum(before, 0))
            )
            r = k @ delta + KN * b.T @ diff
            low, _ = local_test(basis, kb, b, db, r, 0.0, 0.0, full, uncertain, KN)
            self.assertLessEqual(low, 19.0)
            self.assertGreater(low, 0.0)

    def test_linear_correction_with_contact(self):
        k = np.eye(50) * 2e4
        b = self.jump
        gap = np.full(25, -1e-4)
        nominal = KN * self.gram @ gap
        target = nominal + np.linspace(-1e-3, 1e-3, 25)
        expected = np.linalg.solve(
            k + KN * b.T @ self.gram @ b, b.T @ (target - nominal)
        )
        _, _, delta, limits, steps = correct(
            k,
            b,
            self.ix,
            gap[None],
            target[None],
            nominal[None],
            np.zeros(1),
            np.zeros(1),
            None,
        )
        self.assertEqual(steps[0], 1)
        self.assertLess(limits[0, 1], 2.0)
        self.assertLess(np.linalg.norm(expected - delta[0]) * 1e9, limits[0, 1])
        with self.assertRaises(ValueError):
            upper_nm(k, b, delta[0], nominal, -1.0, 0.0, 1.0)
