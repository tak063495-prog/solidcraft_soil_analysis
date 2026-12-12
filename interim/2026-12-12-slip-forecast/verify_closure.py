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

    def test_interior_extremum(self):
        from closure import dot_range

        first = np.array([[-1.0, 0.0], [-1.0, 0.0]])
        out = dot_range(first, -first)
        self.assertEqual(out["coordinates"], [0.0, 1.0, 0.5])
        self.assertEqual(out["minimum"], 0.0)
        self.assertEqual(out["maximum"], 1.0)
        self.assertEqual(dot_range(first, first)["values"], [1.0, 1.0])

    def test_three_levels(self):
        levels = [256, 512, 1024]
        r = analyze([HERE / f"return-{n}.json" for n in levels])
        saved = json.loads((HERE / "closure.json").read_bytes())
        self.assertEqual(r["sha256"], saved["sha256"])
        dot = r["dot_m2"]
        self.assertGreater(dot["before"], 0.0)
        self.assertLess(dot["after"], 0.0)
        for k, v in dot["change"].items():
            np.testing.assert_allclose(
                v, saved["dot_m2"]["change"][k], atol=1e-28, rtol=1e-8
            )
        grid = json.loads((HERE / "return-grid.json").read_bytes())
        item = grid["records"]["plastic_slip/trial"]["observed"]["first_new"]["10"]
        self.assertEqual(dot["before"], item["before_m2"])
        self.assertEqual(dot["after"], item["after_m2"])
        sensitivity = dot["matching_sensitivity"]
        self.assertLess(sensitivity["time_only_m2"]["maximum"], -1.9e-19)
        self.assertGreater(sensitivity["without_time_m2"]["minimum"], 5e-21)
        paths = [read(n)["window"] for n in levels]
        endpoints = [np.array([row[k]["slip_m"][:2] for row in paths]) for k in (0, -1)]
        a, b = [-np.diff(e, axis=0) for e in endpoints]
        for t in np.linspace(*sensitivity["progress"], 51):
            x = np.array(
                [
                    [
                        np.interp(t, [row["t"] for row in p], col)
                        for col in np.array([row["jump_m"][:2] for row in p]).T
                    ]
                    for p in paths
                ]
            )
            d = -np.diff(x - np.array([v["start_m"] for v in r["recontact"]]), axis=0)
            for key, pair in (("time_only_m2", a + d), ("without_time_m2", b - d)):
                self.assertLessEqual(
                    sensitivity[key]["minimum"] - 1e-27, pair[0] @ pair[1]
                )
                self.assertGreaterEqual(
                    sensitivity[key]["maximum"] + 1e-27, pair[0] @ pair[1]
                )

    def test_pair(self):
        result = analyze([HERE / f"return-{n}.json" for n in (256, 512)])
        self.assertIsNone(result["dot_m2"])
        self.assertTrue(all(s["max_arc_error_m"] < 1e-17 for s in result["recontact"]))


if __name__ == "__main__":
    unittest.main()
