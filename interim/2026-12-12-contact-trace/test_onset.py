import json
import unittest

import numpy as np
from coefficient_gap import blend_gap, history
from onset import HERE, LIMIT, MAX_DEPTH, SLIDING, SPATIAL, compare, controls, integrate
from slip_area import RATIO, patches
from spatial import quadrature


def change(d, a):
    length = np.linalg.norm(d, axis=-1)
    scale = np.maximum(0, 1 - a / np.maximum(length, 1e-30))
    return d * scale[..., None]


class Enclosures(unittest.TestCase):
    def test_hinge_is_sharp_and_reversing_trials_are_safe(self):
        d = np.array(
            [
                [[1.0, 0.0], [3.0, 0.0]],
                [[3.0, 0.0], [-3.0, 0.0]],
                [[0.25, 0.0], [-0.25, 0.1]],
            ]
        )
        a = np.full((3, 2), 2.0)
        b = blend_gap(d, a, np.zeros_like(a), np.zeros_like(a))
        self.assertAlmostEqual(b[0], 0.5, places=8)
        self.assertGreaterEqual(b[1], 1.0)
        self.assertEqual(b[2], 0)
        with self.assertRaises(AssertionError):
            blend_gap(d, a, np.zeros_like(a), a)

    def test_arbitrary_perturbed_coefficients_and_convex_blends(self):
        rng = np.random.default_rng(8731)
        n = 1600
        shape = (n, 15)
        for scale in [1e-6, 0.15, 2.0]:
            d = np.array([1.0, 0.0]) + scale * rng.normal(size=(*shape, 2))
            a = rng.uniform(0.4, 1.5, size=(n, 1)) + scale * 0.04 * rng.uniform(
                size=shape
            )
            old = scale * rng.uniform(size=shape) * 0.05
            trace = scale * rng.uniform(size=shape) * 0.04
            radius = blend_gap(d, a, old, trace)
            for _ in range(4):
                w = rng.dirichlet(np.full(15, 0.15), size=n)

                def vectors(k):
                    raw = rng.normal(size=(*shape, k))
                    return raw / np.linalg.norm(raw, axis=2, keepdims=True)

                jump = vectors(3) * trace[..., None]
                trial = d + jump[:, :, :2] - vectors(2) * old[..., None]
                limit = a - RATIO * jump[:, :, 2]
                estimate = np.einsum("bi,bij->bj", w, change(trial, limit))
                actual = change(
                    np.einsum("bi,bij->bj", w, trial), np.sum(w * limit, axis=1)
                )
                self.assertTrue(
                    (np.linalg.norm(actual - estimate, axis=1) <= radius).all()
                )

    def test_degree_four_reproduction(self):
        weights, _, bern = quadrature(3)
        self.assertTrue((weights > 0).all())
        np.testing.assert_allclose(
            weights @ bern, np.full(15, 1 / 15), rtol=0, atol=2e-15
        )

    def test_persistent_slip_and_reversal(self):
        root, _ = patches()
        data = (
            np.tile(
                np.array([[2.0, 0.0, -1.0], [1.0, 0.0, -1.0], [-2.0, 0.0, -1.0]])[
                    :, None, None, :
                ],
                (1, 2, 15, 1),
            )
            * 1e-5
        )
        radii = np.zeros(3)
        for n, value in enumerate([0.5, 0.5, -0.5], 1):
            exact = np.array([value, 0]) * 1e-5
            u, b, e = history(root, data[:n, 0], radii[:n])
            np.testing.assert_allclose(u[0], exact, rtol=0, atol=b[0] + e[0])
            row = integrate(data[:n], radii[:n], depth=2)
            self.assertLessEqual(
                np.linalg.norm(row["duffy_m3"] - exact), row["radius_m3"]
            )
            self.assertFalse(row["omitted_area_m2"])
            self.assertLess(row["same_path_relative"], LIMIT)

    def test_saved_onset(self):
        spatial, sliding = controls()
        saved = json.loads((HERE / "onset.json").read_bytes())
        self.assertEqual(saved["sliding_sha256"], SLIDING)
        self.assertEqual(saved["spatial_sha256"], SPATIAL)
        self.assertEqual(saved["threshold"], LIMIT)
        self.assertEqual(saved["max_depth"], MAX_DEPTH)
        self.assertFalse(saved["passed"])
        self.assertIsNone(saved["full_history_relative_upper"])
        self.assertEqual(
            [(v["case"], v["step"]) for v in saved["rows"]],
            [("minus", i) for i in range(829, 834)]
            + [("plus-860", i) for i in range(830, 834)],
        )
        for old, previous, r in zip(
            [v for v in spatial["rows"] if v["step"] <= 833],
            [v for v in sliding["rows"] if v["step"] <= 833],
            saved["rows"],
            strict=True,
        ):
            disk = r["disk"]
            self.assertEqual(
                sum(k * 0.5 / 4**i for i, k in enumerate(disk["leaves"])), 1
            )
            self.assertLessEqual(
                r["virtual_offset_m3"], r["virtual_radius_m3"] + disk["radius_m3"]
            )
            self.assertLessEqual(
                np.linalg.norm(np.array(disk["duffy_m3"]) - disk["center_m3"]),
                disk["gap_m3"] + disk["rounding_m3"],
            )
            for rule, values in r["rules"].items():
                self.assertEqual(
                    values, compare(disk, old["rules"][rule], previous["rules"][rule])
                )
            if r["step"] == 829:
                self.assertIsNone(disk["same_path_relative"])
                self.assertEqual(disk["omitted_area_m2"], 1)
                continue
            self.assertGreater(disk["lower_m3"], 0)
            self.assertLess(disk["same_path_relative"], LIMIT)
            self.assertLess(r["rules"]["D8"]["frozen_max"], LIMIT)
            for rule in ["D6", "D8"]:
                self.assertGreater(previous["rules"][rule]["path_max"], LIMIT)
                self.assertEqual(
                    r["rules"][rule]["path_max"] <= LIMIT, r["step"] >= 831
                )
