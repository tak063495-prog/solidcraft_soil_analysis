import json
import unittest

import numpy as np
from shared_jump import HERE, LIMIT, ONSET, Integral, compare, first, propagated, rule
from slip_area import RATIO, digest


class SharedJump(unittest.TestCase):
    def test_first_derivative_and_remainder(self):
        rng = np.random.default_rng(830)
        x = np.array(
            [[3.0, 4.0, -2.0], [1.0, 0.0, -1.0], [1.5, 0.0, -1.0], [0.0, 0.0, -1.0]]
        )
        h = np.array([0.1, 0.15, 0.01, 0.5])
        y, jac, error, cross = first(x, h)
        np.testing.assert_array_equal(cross, [False, False, True, False])
        np.testing.assert_allclose(y[0], [1.2, 1.6], rtol=1e-14)
        # A pure normal increment on the sliding branch changes the radius.
        np.testing.assert_allclose(jac[0, :, 2], [0.9, 1.2], rtol=1e-14)
        for _ in range(128):
            u = rng.normal(size=x.shape)
            delta = h[:, None] * u / np.linalg.norm(u, axis=1, keepdims=True)
            v = x + delta
            length = np.linalg.norm(v[:, :2], axis=1)
            truth = (
                v[:, :2] * (np.maximum(0.0, length + RATIO * v[:, 2]) / length)[:, None]
            )
            linear = y + np.einsum("bij,bj->bi", jac, delta)
            self.assertTrue((np.linalg.norm(truth - linear, axis=1) <= error).all())
        with self.assertRaises(AssertionError):
            first(x, h * 3)

    def test_common_perturbation_and_opposite_gradient(self):
        jump = np.tile([3.0, 1.0, -1.0], (2, 15, 1))
        a = Integral(jump, 0.001)
        b = Integral(jump, 0.001)
        for instance in a, b:
            for k in range(2):
                instance.add(k, np.eye(15), np.ones(15) / 30)
        disk = {"lower_m3": 1, "center_m3": [2, 0], "radius_m3": 0.1, "gap_m3": 0.01}
        row = compare(disk, a, b)
        self.assertEqual(row["coupled_m3"], 0.0)
        self.assertGreater(row["separate_m3"], 0.0)
        b.rows *= -1
        opposite = compare(disk, a, b)
        self.assertEqual(opposite["coupled_m3"], opposite["separate_m3"])
        self.assertGreater(propagated(a.rows, a.radius), 0.0)

    def test_constant_jump_and_weights(self):
        data = np.tile([3.0, 4.0, -2.0], (1, 2, 15, 1))
        for level in (4, 7, 8):
            result, skipped = rule(data, np.zeros(1), level)
            self.assertEqual((result.count, skipped), (32, 0))
            np.testing.assert_allclose(result.center, [1.2, 1.6], rtol=1e-13)

    def test_prior_rules_and_new_bounds(self):
        data = json.loads((HERE / "shared-jump.json").read_bytes())
        self.assertEqual(data["onset_sha256"], ONSET)
        self.assertEqual(ONSET, digest(HERE / "onset.json"))
        self.assertEqual(data["limit"], LIMIT)
        self.assertFalse(data["passed"])
        self.assertIsNone(data["full_history_relative_upper"])
        old = json.loads((HERE / "spatial.json").read_bytes())
        for case in ("minus", "plus-860"):
            baseline = next(
                r["rules"]
                for r in old["rows"]
                if r["case"] == case and r["step"] == 830
            )
            tab = data["cases"][case]["rules"]
            for depth, points in [(4, 96), (5, 160), (6, 384), (7, 992), (8, 2336)]:
                key = f"D{depth}"
                row = tab[key]
                self.assertEqual(row["points"], points)
                self.assertLess(row["coupled_m3"], row["separate_m3"])
                self.assertEqual(row["original"], depth % 2 == 0)
                if row["original"]:
                    self.assertEqual(points, baseline[key]["points"])
                    np.testing.assert_allclose(
                        row["integral_m3"],
                        baseline[key]["integral_m3"],
                        atol=1e-22,
                        rtol=0,
                    )
                if depth <= 6:
                    self.assertEqual(row["status"], "above")
                    self.assertGreater(row["minimum"], LIMIT)
                else:
                    self.assertEqual(row["status"], "within")
                    self.assertLess(row["maximum"], LIMIT)
