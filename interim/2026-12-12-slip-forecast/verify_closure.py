import copy
import json
import unittest

import numpy as np
from closure import HERE, analyze, difference, replay


def read(n):
    return json.loads((HERE / f"return-{n}.json").read_bytes())


class RecontactTest(unittest.TestCase):
    def test_straight_slide(self):
        rows = [
            {
                "t": 0.0,
                "jump_m": [0, 0, 1e-6],
                "slip_m": [0] * 3,
                "traction_kpa": [0] * 3,
                "status": "open",
                "accumulated_m": 1e-5,
            },
            {
                "t": 1.0,
                "jump_m": [8e-6, 0, -1e-6],
                "slip_m": [2.5e-6, 0, 0],
                "traction_kpa": [0.3, 0, -1],
                "status": "slip",
                "accumulated_m": 1.25e-5,
            },
        ]
        a = replay(rows)
        self.assertEqual(a["interpolated_contact"], 0.5)
        self.assertAlmostEqual(a["arc_m"], 2.5e-6, places=18)
        self.assertAlmostEqual(a["chord_m"], 4e-6, places=18)
        for k in ("curvature_excess_m", "alignment_loss_m"):
            self.assertAlmostEqual(a[k], 0, places=18)

    def test_reject_changed_history(self):
        rows = read(512)["window"]
        for k, v in [
            ("accumulated_m", 1.0),
            ("status", "open"),
            ("traction_kpa", [0] * 3),
            ("jump_m", [0] * 3),
            ("slip_m", [0] * 3),
            ("t", -1),
        ]:
            bad = copy.deepcopy(rows)
            bad[-2][k] = v
            with self.subTest(key=k), self.assertRaises(ValueError):
                replay(bad)

    def test_windows_and_rotation(self):
        paths = [read(n)["window"] for n in [256, 512]]
        initial = difference(paths, [replay(p) for p in paths])
        self.assertTrue(initial["inside_both_brackets"])
        self.assertAlmostEqual(
            1e9 * initial["arc_difference_m"], -0.612774936, places=8
        )
        self.assertAlmostEqual(
            1e9 * initial["arc_terms_m"]["closure_time"], -0.733947892, places=8
        )
        rot = np.array([[0.6, 0.8], [-0.8, 0.6]])
        for p in paths:
            for row in p:
                for k in ["jump_m", "slip_m", "traction_kpa"]:
                    row[k][:2] = (rot @ row[k][:2]).tolist()
        paths.reverse()
        swapped = difference(paths, [replay(p) for p in paths])
        for k, v in initial["net_terms_m"].items():
            np.testing.assert_allclose(
                swapped["net_terms_m"][k], -rot @ v, atol=2e-17, rtol=0
            )
        for k, v in initial["arc_terms_m"].items():
            self.assertAlmostEqual(swapped["arc_terms_m"][k], -v, places=16)

    def test_512_separate_trace(self):
        from return_path import P7

        a = read(512)
        old = json.loads((P7 / "c01/original512/result.json").read_bytes())
        self.assertEqual([row["prior"] for row in a["stages"]], old["stages"])
        self.assertEqual((a["actual_trials"], a["prior_trials"]), (5710, 5723))
        self.assertFalse(a["original_stage_and_verdict_match"])
        self.assertEqual(a["accepted_return"], 593)
        self.assertEqual(a["return_half_endpoints"], 1186)
        self.assertEqual(a["material_check"]["status_mismatches"], 0)
        self.assertEqual(a["common_grid_differences"]["contact_status"], 0)
        self.assertEqual(
            [
                r["first_acceptance_difference"]["attempt"]
                for r in a["stages"]
                if r["first_acceptance_difference"]
            ],
            [320, 499, 997],
        )

    def test_pair(self):
        result = analyze([HERE / f"return-{n}.json" for n in (256, 512)])
        self.assertIsNone(result["dot_m2"])
        self.assertTrue(all(s["max_arc_error_m"] < 1e-17 for s in result["recontact"]))


if __name__ == "__main__":
    unittest.main()
