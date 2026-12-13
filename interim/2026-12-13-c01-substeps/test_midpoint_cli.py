import copy
import json
import unittest
from types import SimpleNamespace

import numpy as np
from mid_reclosure import MID
from midpoint_cli import GRID, Endpoints, compare_trials, mask, selected
from uniform import HERE, read, sha


def sample():
    return {
        "stage": "geostatic_equilibration",
        "progress_from": 0.0,
        "progress_to": 1 / GRID,
        "accepted": True,
        "reason": "converged_material_force",
        "relative_force_residual": 1e-12,
        "committed_state_unchanged_on_rejection": False,
        "joint_path_error": {
            "maximum_slip_error_m": 0.0,
            "maximum_dissipation_error_kpa_m": 0.0,
            "slip_budget_m": 1e-10,
            "dissipation_budget_kpa_m": 1e-8,
            "endpoint_rebalance_from": [None, None, None],
            "midpoint_progress": 0.5 / GRID,
            "reject": False,
            "proposed_increment": 1 / GRID,
            "old_status": ["stick"] * 32,
            "midpoint_status": ["stick"] * 32,
            "fine_status": ["slip"] * 32,
        },
    }


def source(a):
    result = selected(a)
    result["path"]["closing"] = [[1, [-0.1, -0.2, -0.3]]]
    return result


class MidpointJob(unittest.TestCase):
    def test_retained_report_matches_actual_solver_run(self):
        audit = read(HERE / "midpoint-cli-256.json")
        self.assertEqual(audit["midpoint_sha256"], sha(MID))
        self.assertTrue(audit["complete"])
        self.assertIsNone(audit["checkpoint_generation"])
        self.assertEqual(
            audit["endpoint_matches"], {"frames": 7, "fields": 154, "scalars": 59374}
        )
        job = read(MID)["levels"]["256"]
        self.assertEqual(audit["binding"]["inputs/case.json"], job["input_sha256"])
        self.assertEqual(
            (audit["accepted"], audit["attempts"]), (job["accepted"], job["attempts"])
        )
        report = HERE / "midpoint-run.html"
        self.assertEqual(
            sha(report),
            "5b108cb1978a6c9dfc84c00449ed01205aff6c861d842b015c8681529db2d27c",
        )
        raw = report.read_text(encoding="utf8").split(
            '<script id="report" type="application/json">', 1
        )[1]
        data = json.loads(raw.split("</script>", 1)[0])
        self.assertEqual(data["result"], audit["artifact_sha256"])
        self.assertEqual(data["solver"], audit["binding"]["solver/soil-fem-3d.exe"])
        self.assertEqual(len(data["frames"]), 7)
        self.assertEqual(len(data["pages"]), 3)
        self.assertEqual(data["attempts"]["accepted"], 3100)
        self.assertEqual(data["attempts"]["rejected"], 468)
        self.assertEqual(data["attempts"]["verification"], 0)

    def test_masks_check_all_points(self):
        self.assertEqual(mask(["open"] + ["slip"] * 30 + ["open"]), 2**31 + 1)
        for states in (["stick"] * 31, ["open"] * 31 + ["bad"]):
            with self.assertRaises(ValueError):
                mask(states)

    def test_attempt_prefix_vs_final(self):
        a = sample()
        expected = source(a)
        self.assertEqual(expected["stage"], "geostatic")
        self.assertEqual(compare_trials([a], [expected], True), 1)
        self.assertEqual(compare_trials([a], [expected, expected], False), 1)
        for rows, complete in (([expected], False), ([expected, expected], True)):
            with self.assertRaisesRegex(ValueError, "trial count"):
                compare_trials([a], rows, complete)

    def test_reject_changed_endpoint_status_or_schedule(self):
        a = sample()
        expected = source(a)
        for key, value in (
            ("fine_status", ["open"] + ["slip"] * 31),
            ("proposed_increment", 0.5 / GRID),
            ("friction_event_target", [0.1, 2]),
            ("maximum_slip_error_m", 1e-12),
        ):
            altered = copy.deepcopy(a)
            altered["joint_path_error"][key] = value
            with self.assertRaisesRegex(ValueError, "different trial"):
                compare_trials([altered], [expected], True)
        a["relative_force_residual"] = 1.1e-10
        with self.assertRaisesRegex(ValueError, "unbalanced"):
            compare_trials([a], [source(a)], True)
        a["accepted"] = False
        a["joint_path_error"]["reject"] = True
        with self.assertRaisesRegex(ValueError, "rollback"):
            compare_trials([a], [source(a)], True)

    def test_frame_extraction_rejects_wrong_stage_or_single_scalar(self):
        history = SimpleNamespace(folder=None, grid=lambda name, n: np.zeros((n, 1)))
        mock = SimpleNamespace(
            count=0,
            scalars=0,
            history=history,
            shapes={f"f{j}": (1,) for j in range(22)},
        )
        values = {k: [0.0] for k in mock.shapes}
        with self.assertRaisesRegex(ValueError, "sequence"):
            Endpoints.write(mock, 1, 1.0, values)
        with self.assertRaisesRegex(ValueError, "different endpoint f8"):
            Endpoints.write(mock, 0, 1.0, dict(values, f8=[1e-16]))
