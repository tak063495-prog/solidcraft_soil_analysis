import json
import unittest
from copy import deepcopy

import numpy as np
from sliding_frame import SOURCE, advance, compare, initial, replay_frame
from spatial import HERE, RATIO, digest, replay, summarize


class SlidingFrame(unittest.TestCase):
    def test_sequential_perturbations_stick_slide_and_reversal(self):
        rng = np.random.default_rng(80177)
        n = 256
        history = initial(n)
        actual = np.zeros((n, 2))
        for k in range(48):
            angle = rng.uniform(-np.pi, np.pi, n)
            normal = rng.uniform(2e-5, 5e-4, n)
            # Include the exact kink, nearly zero trials and several angles
            # between consecutive slip directions.
            size = (
                normal
                * RATIO
                * np.tile([0.0, 0.99, 1.0, 1 + 1e-6, 1.001, 1.04, 1.5, 3.0], n // 8)
            )
            jump = np.column_stack(
                [
                    history[0]
                    + size[:, None] * np.column_stack([np.cos(angle), np.sin(angle)]),
                    -normal,
                ]
            )
            radius = normal * rng.uniform(0.0, 0.09, n)
            history = advance(history, jump, radius)
            error = rng.normal(size=(n, 3))
            perturbed = (
                jump + radius[:, None] * error / np.linalg.norm(error, axis=1)[:, None]
            )
            trial = perturbed[:, :2] - actual
            scale = np.minimum(
                1.0,
                -RATIO
                * perturbed[:, 2]
                / np.maximum(np.linalg.norm(trial, axis=1), 1e-100),
            )
            actual = perturbed[:, :2] - scale[:, None] * trial
            slip, bound, axes, cross = history
            delta = actual - slip
            self.assertTrue(np.all(np.linalg.norm(delta, axis=1) <= bound + 1e-17))
            self.assertTrue(
                np.all(
                    abs(delta[:, 0] * axes[:, 1] - delta[:, 1] * axes[:, 0])
                    <= cross + 1e-17
                )
            )
            self.assertTrue(np.all(cross <= bound))

    def test_parallel_sliding_reduces_error_without_changing_solution(self):
        jumps = np.zeros((32, 1, 3))
        jumps[:, 0, 0] = np.arange(2, 34) * 1e-5
        jumps[:, 0, 2] = -1e-5
        args = np.ones((1, 1)), np.ones(1), jumps, np.full(32, 1e-9)
        fixed, uncertain = replay(*args)
        center, tighter = replay_frame(*args)
        np.testing.assert_array_equal(center, fixed)
        self.assertLess(tighter[0], uncertain[0] / 20)
        self.assertGreater(tighter[0], 1e-9)

    def test_uncertain_onset_does_not_reset(self):
        state = initial(1)
        trace = np.array([1e-8])
        stay = advance(state, np.array([[0.0, 0.0, -2e-5]]), trace)
        self.assertEqual(stay[1][0], 0)
        mixed = advance(stay, np.array([[3e-5, 0.0, -2e-5]]), trace)
        self.assertGreater(mixed[1][0], 1.8e-8)
        self.assertEqual(mixed[1][0], mixed[3][0])

    def test_source_integrity_and_monotone_radius(self):
        base = json.loads(SOURCE.read_bytes())
        result = json.loads((HERE / "sliding-frame.json").read_bytes())
        self.assertEqual(result["spatial_sha256"], digest(SOURCE))
        full = deepcopy(base)
        for old, new in zip(full["rows"], result["rows"], strict=True):
            for key, item in new["rules"].items():
                old["rules"][key].update(item)
        full["summary"] = summarize(full["rows"])
        self.assertEqual(compare(base, full), result)
        full["rows"][-1]["rules"]["D8"]["points"] += 16
        with self.assertRaises(AssertionError):
            compare(base, full)
