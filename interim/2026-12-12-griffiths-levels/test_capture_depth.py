"""A periodic save may contain converged gravity without a completed hold frame."""

import copy
import unittest

from capture_depth import checked_generation, checked_history, retained


def recovery(holding):
    n = 7 if holding else 8
    steps = [
        {
            "stage": "geostatic_equilibration",
            "progress_from": j / n,
            "progress_to": (j + 1) / n,
            "accepted": True,
            "relative_force_residual": 2e-9,
        }
        for j in range(n)
    ]
    state = {
        "stage_index": 0,
        "stage_progress": 1,
        "displacement_m": [[0.004, 0.0, 0.0]],
        "active_elements": [True],
        "applied_nodal_load_kn": [0, 0, -1],
        "material_states": [{"last_return": "face", "plastic_work_kpa": 0.02}],
    }
    frame = copy.deepcopy(state)
    frame["stage_progress"] = 0
    last = copy.deepcopy(frame)
    attempts = []
    if holding:
        last.update(stage_index=1, stage_progress=1)
        last["material_states"][0]["last_return"] = "elastic"
        attempts.append(
            {
                "stage": "retain_full_gravity_state",
                "accepted": True,
                "newton_iterations": 0,
                "relative_force_residual": 2e-9,
                "progress_from": 0,
                "progress_to": 1,
            }
        )
    return {
        "schema": "soil-fem-stage-result/4",
        "case": {
            "settings": {"relative_force_tolerance": 1e-8, "geostatic_secant": True}
        },
        "complete": False,
        "failure_reason": "checkpoint_requested",
        "frames": [{"name": "initial_equilibrated", "state": frame}],
        "geostatic": {
            "attempts": steps,
            "complete": True,
            "progress": 1,
            "failure_reason": None if holding else "checkpoint_requested",
            "last_committed": state,
            "final_relative_physical_force_residual": 2e-9,
        },
        "attempts": attempts,
        "reference_displacement_m": state["displacement_m"],
        "last_committed": last,
    }


class CaptureTests(unittest.TestCase):
    def test_full_load_checkpoint_never_behaves_as_final_or_as_incomplete_gravity(self):
        for holding in (False, True):
            run = recovery(holding)
            checked_generation(run, 1)
            with self.assertRaisesRegex(ValueError, "saved progress"):
                checked_generation(run, 2)
            for final in (False, True):
                with self.assertRaises(ValueError):
                    checked_history(run, 8 - int(holding), [], final=final)
            run["complete"] = True
            with self.assertRaisesRegex(ValueError, "after gravity"):
                checked_generation(run, 1)

    def test_strict_zero_increment_hold(self):
        run = recovery(True)
        self.assertEqual(
            retained(run["geostatic"]["last_committed"], run["last_committed"]), 1
        )
        for key, val in (
            ("accepted", False),
            ("progress_to", 0.9),
            ("newton_iterations", 1),
            ("relative_force_residual", 1.01e-8),
        ):
            bad = copy.deepcopy(run)
            bad["attempts"][0][key] = val
            with self.assertRaisesRegex(ValueError, "hold checkpoint"):
                checked_generation(bad, 1)
        for key, val in (
            ("last_return", "tension_edge"),
            ("plastic_work_kpa", 0.02001),
        ):
            bad = copy.deepcopy(run)
            bad["last_committed"]["material_states"][0][key] = val
            with self.assertRaisesRegex(ValueError, "retained materials"):
                checked_generation(bad, 1)
        run["last_committed"]["displacement_m"][0][0] += 0.001
        with self.assertRaisesRegex(ValueError, "held displacement"):
            checked_generation(run, 1)
