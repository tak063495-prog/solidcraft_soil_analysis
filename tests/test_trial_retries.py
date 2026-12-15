"""Audit the partition of a stage by consecutive rejected and accepted attempts."""

import math
import unittest
from copy import deepcopy

from scripts.trial_attempts import ACCEPTED, CUTBACK, INJECTED
from scripts.trial_retries import collect, stage_groups


def row(start, end, *, retry=None, event=None, slip=0.5, work=0.0, refined=True):
    ok = retry is None
    path = {
        "slip_m": slip,
        "slip_budget_m": 1,
        "dissipation_kpa_m": work,
        "dissipation_budget_kpa_m": 2,
        "over_budget": slip > 1 or work > 2,
        "event": event,
        "retry": retry,
    }
    return {
        "from": start,
        "to": end,
        "iterations": 2,
        "residual": 1e-12,
        "accepted": ok,
        "reason": ACCEPTED if ok else CUTBACK if refined else INJECTED,
        "path": path if refined else None,
    }


def stage():
    return {
        "attempts": [
            row(0, 0.25),
            row(0.25, 1, retry=0.75, event=[0.8, 0], work=4),
            row(0.25, 0.75, retry=0.5, event=[0.5, 31]),
            row(0.25, 0.5, slip=1.0, work=2),
            row(0.5, 1, retry=0.9, slip=math.nextafter(1, 2)),
            row(0.5, 0.9),
            row(0.9, 1),
        ]
    }


class TrialRetries(unittest.TestCase):
    def test_groups_and_exact_path_values(self):
        source = stage()
        original = deepcopy(source)
        groups = stage_groups(source, True)
        self.assertEqual(source, original)
        self.assertEqual([g["first"] for g in groups], [0, 1, 4, 6])
        self.assertEqual([g["start"] for g in groups], [0, 0.25, 0.5, 0.9])
        self.assertEqual([len(g["rows"]) for g in groups], [1, 3, 2, 1])
        self.assertEqual(groups[1]["rows"][0], [1, 2, 1e-12, 0.5, 2, [0.8, 0], True])
        self.assertEqual(groups[1]["rows"][1][5:], [[0.5, 31], False])
        self.assertEqual(groups[1]["rows"][2][3:], [1, 1, None, False])
        self.assertTrue(groups[2]["rows"][0][-1])

    def test_rejection_must_not_advance_or_repeat_target(self):
        for position, key, value in [
            (2, "from", 0.26),
            (2, "to", 1),
            (3, "to", 0.45),
            (4, "from", 0.25),
            (5, "iterations", True),
            (6, "residual", math.nan),
            (6, "to", 1.2),
        ]:
            data = stage()
            data["attempts"][position][key] = value
            with self.assertRaises(ValueError):
                stage_groups(data, True)

    def test_event_and_retry_order_and_bounds(self):
        for key, value in [
            ("retry", None),
            ("retry", 0.85),
            ("event", [0.5, 31]),
            ("event", [1, 0]),
            ("event", [0.75, 32]),
            ("event", [0.75, False]),
            ("slip_budget_m", 0),
            ("dissipation_kpa_m", math.inf),
            ("over_budget", False),
        ]:
            data = stage()
            data["attempts"][1]["path"][key] = value
            with self.assertRaises(ValueError):
                stage_groups(data, True)

    def test_injection_and_error_cutback_are_distinct(self):
        data = {
            "attempts": [
                row(0, 1, retry=0.5, refined=False),
                row(0, 0.5, refined=False),
                row(0.5, 1, refined=False),
            ]
        }
        self.assertEqual(
            stage_groups(data, False)[0]["rows"], [[1, 2, 1e-12], [0.5, 2, 1e-12]]
        )
        with self.assertRaisesRegex(ValueError, "reason"):
            stage_groups(data, True)
        data["attempts"][0]["reason"] = CUTBACK
        with self.assertRaisesRegex(ValueError, "reason"):
            stage_groups(data, False)

    def test_no_dropped_tail_or_join_across_stages(self):
        for n in (0, 1, 2, 4, 5, 6):
            with self.assertRaisesRegex(ValueError, "unfinished"):
                stage_groups({"attempts": stage()["attempts"][:n]}, True)
        with self.assertRaisesRegex(ValueError, "complete"):
            collect([])

    def test_cannot_fake_an_accepted_step(self):
        for key, value in (("event", [0.1, 0]), ("slip_m", 1.01), ("retry", 0.15)):
            data = stage()
            data["attempts"][0]["path"][key] = value
            with self.assertRaises(ValueError):
                stage_groups(data, True)
