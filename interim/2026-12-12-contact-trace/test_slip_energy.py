"""Check the integral bound against degree-four evaluation and the stored replay."""

import math
import unittest
from unittest.mock import patch

import numpy as np
from energy_report import (
    LOCAL_OUT,
    LOCAL_PAGE,
    OUT,
    PAGE,
    WIDE_OUT,
    WIDE_PAGE,
    compare,
    load,
    render,
)
from normal_rational import CHILDREN, POWERS
from slip_energy import (
    COARSE,
    DEPTH,
    EXTRA,
    HOT,
    QUARTER,
    N,
    energy,
    energy_bounds,
    refine_selected,
    restrict,
    root,
    selected,
    subdivide,
    tighten,
)


def weights(point):
    a, b, c = point
    return np.array(
        [
            math.comb(4, i) * math.comb(4 - i, j) * a**i * b**j * c**k
            for i, j, k in POWERS
        ]
    )


class EnergyTests(unittest.TestCase):
    def test_wide_ranking_is_stable_across_memory_batches(self):
        def fake_reclose(frames, stop, indices):
            self.assertLessEqual(len(indices), HOT * 2)
            a = np.repeat(indices, 4**EXTRA)
            return a, a + 100, ()

        self.assertEqual(QUARTER, N // 4)
        rng = np.random.default_rng(2013)
        hot = rng.permutation(N)[: QUARTER - 3]
        with patch("slip_energy.reclose", side_effect=fake_reclose) as replay:
            off, local = refine_selected({}, None, hot)
        self.assertEqual(replay.call_count, math.ceil(len(hot) / (2 * HOT)))
        np.testing.assert_array_equal(off, np.repeat(hot, 4**EXTRA))
        np.testing.assert_array_equal(local, off + 100)

    def test_selected_children_preserve_order_and_rounding(self):
        rng = np.random.default_rng(2013)
        raw = rng.integers(
            -(1 << 34), 1 << 34, (2 * 4**COARSE, 2, 3, 15), dtype=np.int64
        )
        ids = np.array([N - 1, 0, 16, N // 2, 3, 17, 15])
        full = subdivide(raw, DEPTH - COARSE)
        expected = subdivide(full[ids], EXTRA)
        np.testing.assert_array_equal(selected(raw, ids), expected)

    def test_child_area_means_and_pointwise_bounds_are_separate(self):
        parents = np.array([5, 7, 9], dtype=np.int64)
        pointwise = parents + 3
        indices = np.array([2, 0])
        count = 4**EXTRA
        child = np.ones(2 * count, dtype=np.int64)
        child[0] = 11
        child[count:] = 6
        sq, cap = tighten(parents, pointwise, indices, child, child + 1)
        self.assertEqual(sq, 25 + 49 + math.ceil((121 + count - 1) / count))
        np.testing.assert_array_equal(cap, [7, 10, 12])
        with self.assertRaisesRegex(ValueError, "unsafe"):
            tighten(parents, pointwise, np.array([2, 2]), child, child + 1)
        with self.assertRaisesRegex(ValueError, "unsafe"):
            tighten(parents, pointwise, indices, child, child - 1)
        child[0] = 1 << 30
        with self.assertRaisesRegex(ValueError, "unsafe"):
            tighten(parents, pointwise, indices, child, child)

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

    def test_refined_comparison_starts_from_the_trial_results(self):
        previous, baseline = compare()
        report, series = compare(refine=True)
        self.assertEqual(report, load(LOCAL_OUT))
        self.assertEqual(render(report, series, refine=True), LOCAL_PAGE.read_bytes())
        self.assertFalse(report["continuum_equilibrium_certified"])
        self.assertIsNone(report["absolute_error_upper"])
        for side, first, maximum in [("plus", 3437, 1033985), ("minus", 3428, 1053525)]:
            with self.subTest(side=side):
                info = report["sides"][side]
                self.assertEqual(info["pending_reload"], [[first, 3463]])
                self.assertEqual(max(row[2] for row in series[side]), maximum)
                for (i, a, b), (j, _, prior) in zip(
                    series[side], baseline[side], strict=True
                ):
                    self.assertEqual((i, a), (j, prior))
                    self.assertTrue(800000 <= b <= a <= 1300000)
                    self.assertEqual(first <= i <= 3463, b > 10**6)
                for key in ("all", "reload"):
                    old = previous["sides"][side]["groups"][key]
                    new = info["groups"][key]
                    self.assertEqual(new["field_bounded"], old["field_bounded"] + 32)
                    self.assertEqual(new["signed_upper_ppb"], old["signed_upper_ppb"])

    def test_quarter_refinement_includes_peaks_outside_the_zoom(self):
        previous, old = compare(refine=True)
        report, series = compare(quarter=True)
        self.assertEqual(report, load(WIDE_OUT))
        self.assertEqual(render(report, series, quarter=True), WIDE_PAGE.read_bytes())
        self.assertFalse(report["continuum_equilibrium_certified"])
        self.assertIsNone(report["absolute_error_upper"])
        for side, first, end, peak, limit in [
            ("plus", 3437, 921, 3486, 988494),
            ("minus", 3428, 919, 3392, 999231),
        ]:
            info = report["sides"][side]
            self.assertEqual(info["pending_reload"], [])
            self.assertEqual(info["pending_all"], [[830, end]])
            self.assertEqual(info["gain"], [[first, 3463]])
            self.assertEqual(
                info["peak_reload"], {"step": peak, "field_upper_ppb": limit}
            )
            self.assertEqual(info["groups"]["reload"]["field_bounded"], 572)
            self.assertEqual(info["groups"]["all"]["field_bounded"], 3327 - (end - 829))
            for group, data in previous["sides"][side]["groups"].items():
                new = info["groups"][group]
                self.assertEqual(new["signed_upper_ppb"], data["signed_upper_ppb"])
                self.assertLessEqual(new["field_upper_ppb"], data["field_upper_ppb"])
            self.assertEqual(len(series[side]), 572)
            for i, (j, a, b) in enumerate(series[side], 3073):
                self.assertEqual(j, i)
                self.assertTrue(0 < b <= a)
                self.assertLessEqual(b, limit)
                if 3393 <= i <= 3485:
                    self.assertEqual(a, old[side][i - 3393][2])
                else:
                    self.assertEqual(a, b)
                self.assertEqual(first <= i <= 3463, a > 1000000)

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
