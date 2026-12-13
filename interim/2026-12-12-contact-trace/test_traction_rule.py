import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from traction_history import arrays, peak, ratio
from traction_replay import balance, digest, integrate
from traction_rule import ALPHA, grid_rule, match, quadrature, shape_at


class TractionRuleTests(unittest.TestCase):
    def test_cardinal(self):
        np.testing.assert_array_equal(shape_at(ALPHA / 4), np.eye(15))
        for values in [
            np.array([[1.0, 1.0, 0.0]]),
            np.array([[-0.1, 0.6, 0.5]]),
            np.full((1, 3), np.nan),
        ]:
            with self.assertRaises(ValueError):
                shape_at(values)

    def test_all_moments(self):
        # Eight distinct first coordinates allow a nonzero vanishing octic.
        w8, x8, _ = quadrature(8)
        with self.assertRaisesRegex(ValueError, "rank"):
            match(x8, w8 / 2)
        w, x, _ = quadrature(9)
        perturbed = w * np.linspace(0.99999, 1.00001, len(w))
        corrected = match(x, perturbed / (2 * perturbed.sum()))
        self.assertTrue(np.all(corrected > 0))
        for i in range(9):
            for j in range(9 - i):
                poly = x[:, 0] ** i * x[:, 1] ** j
                self.assertAlmostEqual(
                    float(corrected @ poly), float(w @ poly / 2), places=14
                )
        with self.assertRaisesRegex(ValueError, "rank"):
            match(np.full_like(x, 1 / 3), w / 2)
        with self.assertRaisesRegex(ValueError, "positive"):
            match(x, -w / 2)

    def test_grid(self):
        ids = np.stack((np.arange(15), np.arange(10, 25)))
        mass = None
        for d in (0, 2, 3, 4, 5, 6):
            q, w = grid_rule(d, ids)
            self.assertEqual(q.shape, (72 * 4**d, 25))
            np.testing.assert_allclose(q.sum(axis=1), 1, rtol=0, atol=3e-15)
            self.assertAlmostEqual(float(w.sum()), 1.0)
            actual = (q.T * w) @ q
            if mass is not None:
                np.testing.assert_allclose(mass, actual, rtol=0, atol=2e-14)
            mass = actual
        with self.assertRaises(ValueError):
            grid_rule(-1, ids)
        with self.assertRaises(ValueError):
            grid_rule(7, ids)

    def test_open_and_reverse(self):
        target = np.zeros((5, 25, 3))
        target[:, 0] = (
            np.array([[0, 0, -1], [2, 0, -1], [4, 0, 1], [6, 0, -1], [-2, 0, -1]])
            * 1e-5
        )
        shape = np.zeros((1, 25))
        shape[0, 0] = 1
        rows, _ = integrate(target, shape, {"a": [1.0]}, np.ones(5, dtype=bool))
        force, signed, counts = rows["a"]
        np.testing.assert_allclose(force[:, 0, 0], [0, 3, 0, 2, -3], atol=1e-14)
        np.testing.assert_allclose(force[:, 0, 2], [-10, -10, 0, -10, -10], atol=1e-14)
        np.testing.assert_allclose(
            signed[:, 0], np.array([0, 0.5, 3, 3, -2.5]) * 1e-5, atol=1e-18
        )
        np.testing.assert_array_equal(counts[:, 3], [1, 1, 1, 1, 2])
        np.testing.assert_array_equal(counts[:, :3].argmax(axis=1), [1, 2, 0, 1, 2])
        with self.assertRaises(InterruptedError):
            integrate(
                target, shape, {"a": [1.0]}, np.ones(5, dtype=bool), stop=Path(__file__)
            )

    def test_balance_and_missing_denominator(self):
        load = np.ones((3, 25, 3))
        before = np.stack((-load, load), axis=1)
        np.testing.assert_array_equal(
            balance(load, before, np.ones(3), np.full(3, 2)), np.full(3, 0.5)
        )
        score = ratio(np.array([1.0, 2.0]), np.zeros(2))
        self.assertIsNone(score["relative"])
        self.assertEqual(
            peak(np.array([10.0, 3.0, 5.0]), np.array([1, 2])),
            {"step": 3, "value": 5.0},
        )

    def test_cache_changed(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "data.npz"
            np.savez(path, v=np.array([1, 2]))
            expected = digest(path)
            np.testing.assert_array_equal(arrays(path, expected)["v"], [1, 2])
            np.savez(path, v=np.array([1, 3]))
            with self.assertRaisesRegex(ValueError, "changed"):
                arrays(path, expected)
            np.savez(path, v=np.array([1.0, np.nan]))
            with self.assertRaisesRegex(ValueError, "nonfinite"):
                arrays(path, digest(path))
