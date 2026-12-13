import json
import unittest

import numpy as np
from blend_frame import enclose
from common_mesh import LIMIT, verify_saved
from late_slip import integrate
from slip_area import HERE, RATIO
from test_onset import change


class BlendFrame(unittest.TestCase):
    def test_all_53_steps_and_retained_failures(self):
        series = verify_saved()
        self.assertEqual(set(series), {"plus-860", "minus"})
        for case, n, prefix, points in (
            ("plus-860", 31, 22, 1765557),
            ("minus", 21, 19, 1334673),
        ):
            rows = series[case]["rows"]
            measured = [r for r in rows if r["relative_upper"] is not None]
            self.assertEqual(len(measured), n)
            self.assertEqual(
                sum(r["inside_continuous_prefix"] for r in measured), prefix
            )
            self.assertEqual(series[case]["mesh"]["points"], points)
            worst = max(measured, key=lambda r: r["relative_upper"])
            self.assertEqual(worst["step"], 839)
            self.assertLess(worst["relative_upper"], LIMIT)
        for level in (7, 9):
            saved = json.loads((HERE / f"late-{level}.json").read_bytes())
            self.assertFalse(saved["passed"])
            self.assertIsNone(saved["full_history_relative_upper"])
            self.assertEqual([r["step"] for r in saved["rows"]], list(range(856, 861)))
            for r in saved["rows"]:
                self.assertEqual(r["relative_upper"] <= LIMIT, level == 9)
                self.assertEqual(
                    r["relative_upper"], r["absolute_upper_m3"] / r["lower_m3"]
                )

    def test_projected_axial_reset_requires_a_sliding_segment(self):
        n = 2
        axes = np.tile([1.0, 0.0], (n, 1))
        gap = np.array([0.1, 0.1])
        cross = np.zeros(n)
        d = np.tile([2.0, 0.0], (n, 15, 1))
        prior = np.zeros((n, 15))
        limit = np.broadcast_to(np.array([[1.0], [1.95]]), prior.shape)
        size, direction, q = enclose((gap, axes, cross), d, limit, prior, prior)
        self.assertLess(size[0], 0.02)
        self.assertGreaterEqual(size[1], gap[1])
        np.testing.assert_array_equal(direction, axes)
        self.assertTrue(np.all(q <= size))

    def test_uncertain_rotation_projection_and_stick(self):
        rng = np.random.default_rng(856)
        n = 720
        for scale in (1e-6, 0.02, 0.2):

            def unit(shape, k):
                a = rng.normal(size=(*shape, k))
                return a / np.linalg.norm(a, axis=-1, keepdims=True)

            axes = unit((n,), 2)
            a = rng.uniform(0.65, 1.25, size=(n, 1)) + scale * rng.random((n, 15))
            d = unit((n, 1), 2) + scale * rng.normal(size=(n, 15, 2))
            gap = rng.uniform(0.01, 0.12, size=n)
            cross = gap * rng.random(n) ** 2
            trace = scale * 0.3 * rng.random(a.shape)
            prior = scale * 0.6 * rng.random(a.shape)
            bound, nxt, sides = enclose((gap, axes, cross), d, a, prior, trace)
            for _ in range(10):
                # The old discrepancy can be radial, transverse or a combination.
                v = cross * rng.uniform(-1, 1, size=n)
                u = np.sqrt(gap**2 - v**2) * rng.choice([-1, 1], size=n)
                e = u[:, None] * axes + v[:, None] * np.column_stack(
                    (-axes[:, 1], axes[:, 0])
                )
                delta = unit(a.shape, 3) * trace[..., None]
                trial = d + delta[:, :, :2] - prior[..., None] * unit(a.shape, 2)
                limit = a - RATIO * delta[:, :, 2]
                weights = rng.dirichlet(np.full(15, 0.1), size=n)
                t = np.einsum("bi,bij->bj", weights, trial) - e
                exact = e + change(t, np.sum(weights * limit, axis=1))
                projected = np.einsum("bi,bij->bj", weights, change(trial, limit))
                diff = exact - projected
                tangential = nxt[:, 0] * diff[:, 1] - nxt[:, 1] * diff[:, 0]
                self.assertTrue(np.all(np.linalg.norm(diff, axis=1) <= bound))
                self.assertTrue(np.all(abs(tangential) <= sides))

    def test_common_mesh_uses_history_and_not_just_final_step(self):
        path = (
            np.tile(
                np.array([[2.0, 0.0, -1.0], [1.0, 0.0, -1.0], [-2.0, 0.0, -1.0]])[
                    :, None, None, :
                ],
                (1, 2, 15, 1),
            )
            * 1e-5
        )
        rows, q, info = integrate(path, np.zeros(3), [1, 2, 3], 3, [1e-9] * 3)
        expected = np.array([[0.5, 0], [0.5, 0], [-0.5, 0]]) * 1e-5
        np.testing.assert_allclose(rows[:, :2], expected, atol=1e-15, rtol=0)
        np.testing.assert_allclose(q, expected, atol=1e-15, rtol=0)
        self.assertEqual(info["points"], 18)
        with self.assertRaises(AssertionError):
            integrate(path, np.zeros(3), 2, 3, 0)
        with self.assertRaises(AssertionError):
            integrate(path, np.zeros(3), [2, 14, 3], 3, 1e-9)
