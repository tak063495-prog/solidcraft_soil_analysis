import json
import unittest

from opening_first import first
from uniform import HERE, read, sha


class RetainedOpeningTests(unittest.TestCase):
    def test_stage_exceptions_and_changes(self):
        study = read(HERE / "opening-comparison.json")
        self.assertEqual(study["control_sha256"], sha(HERE / "transfer.json"))
        self.assertEqual(study["baseline_split"], read(HERE / "opening-base.json"))
        self.assertTrue(study["finite_three_level_gate"])
        self.assertEqual(
            (study["common_coordinates"], study["meets_on_prefix"]), (1792, 22)
        )
        missing = {
            (k, s)
            for k, f in study["fields"].items()
            for s, m in f["by_stage"].items()
            if not m["meets"]
        }
        self.assertEqual(missing, {("reaction", "recontact"), ("void", "geostatic")})
        for k in ["plastic_slip", "accumulated"]:
            for stage in ("open", "recontact", "reverse"):
                metric = study["fields"][k]["by_stage"][stage]
                self.assertTrue(metric["meets"])
                self.assertGreater(metric["observed_order"], 0)
            for change in study["changes"].values():
                self.assertEqual(change[k]["first_changed_grid_index"], 521)

    def test_opening_evidence(self):
        data = read(HERE / "opening-first.json")
        self.assertEqual(
            data["comparison_sha256"], sha(HERE / "opening-comparison.json")
        )
        for n, prefix, point in [(256, 851, 11), (512, 1278, 6), (1024, 2277, 6)]:
            row = data["levels"][str(n)]
            self.assertEqual(row["identical_trials"], prefix)
            self.assertEqual(row["candidate"]["path"]["event"][1], point)
            evidence = first(
                [json.dumps(row["original"])], [json.dumps(row["candidate"])], n
            )
            self.assertEqual(evidence["distance_to_end"], row["distance_to_end"])


class FirstDifferenceTests(unittest.TestCase):
    def setUp(self):
        self.n = 256
        self.delta = 1 / (65536 * self.n)
        self.base = {
            "stage": "open",
            "accepted": True,
            "rolled_back": False,
            "reason": "converged_material_force",
            "to": 0.5,
            "path": {
                "masks": [0, 0, 4],
                "midpoint": 0.4,
                "slip": 0.0,
                "work": 0.0,
                "slip_budget": 1.0,
                "work_budget": 1.0,
                "rebalance": [None] * 3,
                "event": None,
                "rejected": False,
            },
        }
        self.base["from"] = 0.3
        self.tested = dict(
            self.base,
            accepted=False,
            rolled_back=True,
            reason="joint_global_path_error_cutback",
            path=dict(
                self.base["path"], event=[0.5 - self.delta / 2, 2], rejected=True
            ),
        )

    def compare(self):
        return first(
            [b"{}", json.dumps(self.base)], [b"{}", json.dumps(self.tested)], self.n
        )

    def test_new_event_at_end(self):
        self.assertEqual(self.compare()["identical_trials"], 1)
        self.assertEqual(self.compare()["distance_to_end"], self.delta / 2)
        for multiple in [0.125, 1.0, 2.0]:
            self.tested["path"]["event"][0] = 0.5 - multiple * self.delta
            with self.assertRaisesRegex(ValueError, "minimum"):
                self.compare()

    def test_wrong_point(self):
        self.tested["path"]["event"][1] = 1
        with self.assertRaisesRegex(ValueError, "opening point"):
            self.compare()

    def test_must_match_local_values_and_restore_parent(self):
        self.tested["rolled_back"] = False
        with self.assertRaisesRegex(ValueError, "decision"):
            self.compare()
        self.tested["rolled_back"] = True
        self.tested["path"]["work"] = 1e-12
        with self.assertRaisesRegex(ValueError, "local solution"):
            self.compare()
