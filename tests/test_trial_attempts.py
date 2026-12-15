"""The trial's accepted/rejected summary covers both initialization and loading."""

import unittest
from copy import deepcopy

from scripts.trial_attempts import (
    ACCEPTED,
    CUTBACK,
    INJECTED,
    case,
    counts,
    path_error,
    stages,
)


def attempt(a, b, reason=ACCEPTED, stage="shear"):
    return {
        "stage": stage,
        "progress_from": a,
        "progress_to": b,
        "accepted": reason == ACCEPTED,
        "reason": reason,
        "newton_iterations": 3,
        "relative_force_residual": 1e-13,
        "committed_state_unchanged_on_rejection": reason != ACCEPTED,
    }


def audit(slip=0, work=0, event=None):
    record = {
        "slip_errors_m": [[0, -slip, 0]] + [[0, 0, 0]] * 31,
        "dissipation_errors_kpa_m": [-work] + [0] * 31,
        "maximum_slip_error_m": slip,
        "maximum_dissipation_error_kpa_m": work,
        "slip_budget_m": 1,
        "dissipation_budget_kpa_m": 2,
        "actual_increment": 1,
        "midpoint_progress": 0.5,
        "proposed_increment": 0.25,
        "hidden_midpoint_switch_points": 0,
        "endpoint_disagreement_points": 0,
        "reject": slip > 1 or work > 2 or event is not None,
    }
    for key in ["old", "midpoint", "coarse", "fine"]:
        record[key + "_status"] = ["stick"] * 32
    if event is not None:
        record["friction_event_target"] = event
    return record


class TrialAttempts(unittest.TestCase):
    def test_initial_and_loading_counts(self):
        initial = [attempt(0, 1, INJECTED), attempt(0, 0.5), attempt(0.5, 1)]
        for x in initial:
            x["stage"] = "geostatic_equilibration"
        data = {
            "complete": True,
            "geostatic": {"complete": True, "progress": 1, "attempts": initial},
            "frames": [{"name": "initial_equilibrated"}, {"name": "small_reload"}],
            "attempts": [attempt(0, 1, stage="small_reload")],
        }
        first, second = case("Column", data)
        self.assertEqual(first["name"], "initial_equilibrated")
        self.assertEqual(
            counts(first),
            {"attempts": 3, "iterations": 9, "accepted": 2, "injected": 1},
        )
        self.assertEqual(counts(second)["accepted"], 1)
        data["geostatic"]["progress"] = 0.5
        with self.assertRaisesRegex(ValueError, "geostatic"):
            case("Column", data)

    def test_injected_rejection_cannot_move_committed_state(self):
        rows = [attempt(0, 1, INJECTED), attempt(0, 0.5), attempt(0.5, 1)]
        for change in (
            {"committed_state_unchanged_on_rejection": False},
            {"reason": CUTBACK},
            {"newton_iterations": True},
            {"relative_force_residual": float("nan")},
        ):
            modified = deepcopy(rows)
            modified[0].update(change)
            with self.assertRaises(ValueError):
                stages("WetCycle", ["shear"], modified)
        rows[1]["progress_from"] = 0.25
        with self.assertRaisesRegex(ValueError, "discontinuous"):
            stages("WetCycle", ["shear"], rows)
        with self.assertRaisesRegex(ValueError, "incomplete"):
            stages("WetCycle", ["shear"], rows[:1])

    def test_strict_error_limits(self):
        self.assertFalse(path_error(audit(1, 2), 0, 1, True)["over_budget"])
        for s, d in ((2, 0), (1, 3), (2, 3)):
            self.assertTrue(path_error(audit(s, d), 0, 1, False)["over_budget"])
            with self.assertRaisesRegex(ValueError, "decision"):
                path_error(audit(s, d), 0, 1, True)

    def test_status_differences_do_not_imply_rejection(self):
        record = audit()
        record["midpoint_status"][1] = "open"
        record["fine_status"][0] = "slip"
        with self.assertRaisesRegex(ValueError, "point state"):
            path_error(record, 0, 1, True)
        record.update(hidden_midpoint_switch_points=1, endpoint_disagreement_points=1)
        detail = path_error(record, 0, 1, True)
        self.assertEqual((detail["hidden"], detail["disagreement"]), (1, 1))

    def test_event_and_budget_are_distinct(self):
        data = [(0, [0.25, 31]), (2, None), (2, [0.5, 7])]
        rows = [
            dict(
                attempt(0, 1, CUTBACK),
                iterations=3,
                path=path_error(audit(s, event=e), 0, 1, False),
            )
            for s, e in data
        ]
        self.assertEqual(
            counts({"attempts": rows}),
            {
                "attempts": 3,
                "iterations": 9,
                "event_only": 1,
                "budget_only": 1,
                "both": 1,
                "before_event": 1,
            },
        )
        for event in ([0.25, 32], [0.125, 3], [1, 0], [0.25, False]):
            with self.assertRaises(ValueError):
                path_error(audit(event=event), 0, 1, False)

    def test_check_the_actual_retry_not_just_the_event(self):
        first = dict(attempt(0, 1, CUTBACK), joint_path_error=audit(2, event=[0.5, 6]))
        wrong = dict(attempt(0, 0.5), joint_path_error=audit())
        with self.assertRaisesRegex(ValueError, "discontinuous"):
            stages("WetRefined", ["shear"], [first, wrong])

    def test_detect_modified_point_errors(self):
        for field, value in [
            ("slip_errors_m", []),
            ("maximum_slip_error_m", 0.01),
            ("dissipation_budget_kpa_m", 0),
        ]:
            data = audit()
            data[field] = value
            with self.assertRaises(ValueError):
                path_error(data, 0, 1, True)
