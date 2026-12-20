"""Check the absolute-slip fallback and the unresolved 877 trial."""

import json
import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent.parent), str(HERE.parent / "2026-12-12-contact-trace")]
from transport_response import B, directional_bound, joint_bound

from scripts import trial_cycle as tc
from scripts import trial_validation as view


class TestContact(unittest.TestCase):
    def test_net_force_not_absolute(self):
        # Equal and opposite force contributions can cancel before transport.
        # Use a nonzero direct term even with zero net force.
        zero = np.zeros(25, object)
        first = np.full(25, 4, object)
        absolute = np.full(25, 10, object)
        ops = np.zeros((9, 25, 25), object)
        for solver in (directional_bound, joint_bound):
            shifted, bound, _ = solver(zero, first, ops, 1, B // 4, absolute=absolute)
            np.testing.assert_array_equal(bound, zero)
            np.testing.assert_array_equal(shifted, first * (B // 4))

    def test_trial(self):
        data = json.loads((HERE / "diagnostic.json").read_bytes())
        prior = view.FILES["fixed-876.json"]
        incoming = view.incoming(view.evidence("feedback-877.json"), 876)
        self.assertEqual(
            tc.trial(data, incoming, prior), {"plus": 103806453, "minus": 103812535}
        )
        for side in ("plus", "minus"):
            raw = data["sides"][side]["after"]
            raw["status"] = "below"
            with self.assertRaises(ValueError):
                tc.trial(data, incoming, prior)
            raw["status"] = "unresolved"
        with self.assertRaises(ValueError):
            tc.trial(data, incoming, "0" * 64)

    def test_inherited_square_rounding(self):
        from check_guard import replace_square

        after = {"history_upper": 10, "mixed_upper": 13, "upper": 13}
        # sqrt(13^2 - 9^2 + 5^2) rounds up to 11.
        self.assertEqual(replace_square(after, 10, 5), 11)
        self.assertEqual(replace_square(after, 10, 10), 13)
        with self.assertRaises(ValueError):
            replace_square(after, 10, 11)

    def test_rational_direction(self):
        from recenter import directions, driver

        vertices = directions(100000000, 1100000000)
        rng = np.random.default_rng(877)
        for _ in range(150):
            slope = rng.uniform(0.1, 1.1)
            v = np.array([1.0, slope]) / np.hypot(1.0, slope)
            u = np.array([-v[1], v[0]])
            loss = int(rng.integers(0, B))
            xyz = rng.integers(-(10**9), 10**9, 3).tolist()
            shift = np.array(xyz[:2])
            exact = np.hypot(v @ shift + 1.5 * xyz[2], (u @ shift) * loss / B)
            self.assertLessEqual(exact, driver(*xyz, vertices, loss))

    def test_separate_shifted_candidate(self):
        prior = view.FILES["fixed-876.json"]
        for side, upper in (("plus", 98008497), ("minus", 98014292)):
            doc = view.evidence("shift-" + side + ".json")
            trial = {
                side: view.evidence("diagnostic.json")["sides"][side]["after"]["upper"]
            }
            checked = tc.shifted(doc, side, trial, prior)
            self.assertEqual(checked["force"], upper)
            self.assertEqual(checked["shift"], 2842)
            doc["after"]["sum_upper"] = 10**8
            with self.assertRaises(ValueError):
                tc.shifted(doc, side, trial, prior)
