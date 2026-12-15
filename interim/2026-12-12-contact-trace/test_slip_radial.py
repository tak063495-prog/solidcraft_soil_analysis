"""Test the two-path shear certificate independently of the archived solutions."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from radial_integrals import (
    accumulate,
    active,
    band,
    check_probes,
    locate,
    oriented,
    signed_rows,
    squared_totals,
)
from radial_report import lower_ratio, status, tighten
from slip_axis import D, X, Y
from slip_combined import N
from slip_history import U
from slip_radial import SCALE, fraction, step, times


class RadialProjection(unittest.TestCase):
    def enclosed(self, box, expected):
        lo, hi = box
        self.assertTrue(np.all(lo <= expected + 1e-6) and np.all(expected <= hi + 1e-6))

    def test_interval_rounding_with_signs(self):
        rng = np.random.default_rng(842)
        raw = rng.integers(-(2**29), 2**29, (4, 4096), dtype=np.int64)
        a, b = np.sort(raw[:2], axis=0), np.sort(raw[2:], axis=0)
        for x in a:
            for y in b:
                self.enclosed(times(a, b), x * y / SCALE)
        den = np.sort(abs(b) + 1, axis=0)
        for x in a:
            for y in den:
                self.enclosed(fraction(a, den), x * SCALE / y)
        with self.assertRaisesRegex(ValueError, "divisor"):
            fraction(a, (-den[0], den[1]))
        with self.assertRaisesRegex(ValueError, "product"):
            times(a, b * 128)

    def test_direct_elastic_replay_including_single_path_clipping(self):
        rng = np.random.default_rng(2013)
        n = 192
        width = 11
        # Each sample is one fixed position in a cell; the weights do not
        # change from one path or load step to the next.
        weights = rng.dirichlet(np.ones(15), size=n)
        origin = np.zeros((n, 2, 3, 1), dtype=np.int64)
        origin[:, :, 0] = rng.integers(58000000, 67000000, (n, 1, 1))
        origin[:, :, 1] = rng.integers(-12000000, 12000000, (n, 1, 1))
        origin[:, :, 2] = rng.integers(50000000, 54000000, (n, 1, 1))
        old = state = None
        modes = set()
        for k in range(35):
            if k:
                origin[:, :, 0] += 3000000 if k < 15 or k > 23 else -2500000
                origin[:, :, 1] += rng.integers(-850000, 850000, (n, 1, 1))
                origin[:, :, 2] += rng.integers(-250000, 250000, (n, 1, 1))
            f = origin + rng.integers(-1800, 1800, (n, 2, 3, 15))
            f[:, 1] += rng.integers(-1000000, 1000000, (n, 3, 1))
            state = step(f, width, old, state)
            t = np.einsum("nijk,nk->nij", f + rng.random(f.shape) * width, weights)
            if not k:
                elastic = t[:, :, :2].copy()
                previous = t
            z = elastic + t[:, :, :2] - previous[:, :, :2]
            norms = np.linalg.norm(z, axis=2)
            radius = t[:, :, 2] * 1.5
            modes.update(map(tuple, norms > radius))
            elastic = z * np.minimum(1, radius / norms)[:, :, None]
            slip = t[:, :, :2] - elastic
            diff = slip[:, 0] - slip[:, 1]
            direction = z[:, 0] / norms[:, 0, None]
            for j, trial in enumerate((state.a, state.b)):
                self.enclosed(trial.norm, norms[:, j])
                self.enclosed(trial.margin, norms[:, j] - radius[:, j])
                self.enclosed(trial.slip, slip[:, j])
            self.enclosed(state.x, (diff * direction).sum(1))
            self.enclosed(
                state.y, direction[:, 0] * diff[:, 1] - direction[:, 1] * diff[:, 0]
            )
            self.enclosed(signed_rows(state), diff)
            old, previous = f, t
        self.assertEqual(
            modes, {(True, True), (True, False), (False, True), (False, False)}
        )

    def test_fixed_pressure_opposite_order_and_large_sums(self):
        n = 2048
        data = np.zeros((n, 2, 3, 15), np.int64)
        data[:, :, 0] = 80000000
        data[:, :, 2] = 60000000
        state = step(data, 1)
        for _ in range(3):
            old = data.copy()
            data[:, :, 0] += 42000000
            data[:, 1, 0] += 1000
            state = step(data, 1, old, state)
        fields, sums = accumulate(state, data, 1)
        self.assertLessEqual(fields[0], n * 3000**2)
        self.assertGreaterEqual(fields[1], n * 3000**2)
        self.assertGreater(fields[2], 2**63)
        self.assertLessEqual(fields[2], n * 116003000**2)
        self.assertGreaterEqual(fields[3], n * 116003000**2)
        self.assertLessEqual(squared_totals(sums)[0], (n * 3000) ** 2)
        self.assertGreaterEqual(squared_totals(sums)[1], (n * 3000) ** 2)
        self.assertGreater(squared_totals(sums)[2], 2**63)
        with self.assertRaisesRegex(ValueError, "sample"):
            check_probes(
                np.ones((1, 2)), np.zeros((1, 2)), np.array([0]), np.array([0]), state
            )

    def test_rotation_and_convex_sticking(self):
        t = np.full((2, 3, 15), 7, dtype=object)
        t[:, 1] = -5
        raw = oriented(t, U)
        x, y, z = raw[0, :, 0]
        self.assertEqual((x, y, z), ((7 * X - 5 * Y) // D, (-5 * X - 7 * Y) // D, 7))
        f = np.zeros((3, 2, 3, 15), np.int64)
        f[:, :, 2] = 100
        f[1, 0, 0, 7] = 150
        f[2, 1, 1, 0] = -151
        np.testing.assert_array_equal(active(f, 1), [False, True, True])
        f[0, 1, 2, 1] = 0
        with self.assertRaisesRegex(ValueError, "compression"):
            active(f, 1)

    def test_reject_unresolved_steps_and_invalid_boxes(self):
        f = np.zeros((1, 2, 3, 15), np.int64)
        f[:, :, 2] = 10000000
        with self.assertRaisesRegex(ValueError, "undefined"):
            step(f, 2)
        f[:, :, 0] = 100
        state = step(f, 2)
        large = f.copy()
        large[:, :, 0] += 70000000
        with self.assertRaisesRegex(ValueError, "multiple"):
            step(large, 2, f, state)
        with self.assertRaisesRegex(ValueError, "invalid"):
            step(large * 10, 1)
        with self.assertRaisesRegex(ValueError, "skipped"):
            check_probes(
                np.array([[2, 3]]), np.zeros((1, 2)), np.array([0]), None, None
            )

    def test_probe_cell_order_and_stop(self):
        points = np.array([[0.2, 0.6], [0.7, 0.21], [0.5, 0.5]])
        ids, cells = locate(points, 6)
        self.assertTrue(np.all(cells[ids == 0] < 4**6))
        self.assertTrue(np.all(cells[ids == 1] >= 4**6))
        self.assertGreater((ids == 2).sum(), 1)
        with self.assertRaisesRegex(ValueError, "missing"):
            locate(np.array([[2.0, 1.0]]), 5)
        f = np.zeros((2 * 4**5, 2, 3, 15), np.int64)
        f[:, :, 2] = 700
        f[0, 0, 0] = 1500
        with TemporaryDirectory() as tmp:
            stop = Path(tmp) / "stop"
            stop.touch()
            with self.assertRaises(InterruptedError):
                band({829: f, 830: f}, {}, points, 830, 830, 6, stop)

    def test_unrounded_limit_and_inconsistent_inputs(self):
        self.assertEqual(status(1000000, 1000001), "unknown")
        self.assertEqual(status(1000000, 1000000), "within")
        self.assertEqual(status(1000001, 1000001), "exceeds")
        self.assertEqual(lower_ratio(1, 1000000), 1000000)
        with self.assertRaisesRegex(ValueError, "precision"):
            lower_ratio(10**10 + 1, 10**16)
        for depth in [6, 7, 10]:
            m = 2 * 4**depth
            bound = (depth, 1, 1, 10**6, 10**6, 0, 1, 10**6, 10**6)
            with self.assertRaisesRegex(ValueError, "empty"):
                tighten((0, 0, 1, 1), bound)
            old = (N * 4, N * 2, 1, 1)
            data = (
                depth,
                m,
                m,
                m * 10**6,
                m * 10**6,
                0,
                m * m,
                m * m * 10**6,
                m * m * 10**6,
            )
            result, relative = tighten(old, data)
            self.assertEqual(result, (N, N, 1000, 1000))
            self.assertEqual(relative[0][1:], [1000000, 1000000])
            self.assertEqual(relative[1][1:], [0, 1000000])
