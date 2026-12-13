import unittest

import numpy as np
from assess import STAGES
from precision_transfer import exceptions
from reload import ANCHOR, check_case, refine
from reload_audit import BEFORE, GRID, sensitivity, validate_prefix
from uniform import CAP, HERE, LEVELS, read, sha


class ReloadTests(unittest.TestCase):
    def test_stored_trial_limits_and_stage_scores(self):
        report = read(HERE / "reload.json")
        old = read(HERE / "reference-volume.json")
        self.assertEqual(
            report["seed_volume_sha256"], sha(HERE / "reference-volume.json")
        )
        self.assertEqual(report["seed_exceptions"], exceptions(old))
        self.assertEqual(exceptions(old), {"plastic_dissipation": ["return"]})
        self.assertEqual(report["observed_exceptions"], exceptions(report))
        self.assertEqual(exceptions(report), {})
        self.assertTrue(report["finite_three_level_gate"])
        self.assertEqual(report["common_coordinates"], len(STAGES) * GRID)
        self.assertEqual(len(report["fields"]), 22)
        for row in report["fields"].values():
            self.assertTrue(row["common"]["meets"])
            self.assertEqual(set(row["by_stage"]), set(STAGES))
            self.assertTrue(
                all(
                    v["points"] == GRID and v["meets"] for v in row["by_stage"].values()
                )
            )
        for n, total, prior in zip(
            LEVELS, (3588, 5062, 8483), (2205, 3329, 5844), strict=True
        ):
            key = str(n)
            rec = report["levels"][key]
            self.assertTrue(rec["complete"])
            self.assertEqual(rec["attempts"], total)
            self.assertEqual(rec["input_sha256"], old["levels"][key]["input_sha256"])
            self.assertEqual(sum(s["attempts"] for s in rec["stages"]), total)
            for stage in rec["stages"]:
                self.assertLessEqual(stage["attempts"], CAP)
                self.assertLessEqual(stage["max_force"], 1e-10)
                self.assertLessEqual(stage["max_slip_ratio"], 1.0)
                self.assertLessEqual(stage["max_work_ratio"], 1.0)
            self.assertEqual(rec["reassembly"]["measured"], GRID * len(STAGES))
            self.assertLessEqual(
                rec["reassembly"]["maxima"]["force_residual_ratio"], 1e-10
            )
            change = report["seed_comparisons"][key]
            self.assertEqual(change["unchanged_prefix_attempts"], prior)
            self.assertFalse(change["schedule"]["same_decisions"])
            self.assertEqual(
                sum(
                    v["first_changed_grid_index"] is not None
                    for v in change["fields"].values()
                ),
                14,
            )
            validate_prefix([], [], change)

    def test_direction_recovery_does_not_imply_lower_error_norms(self):
        report = read(HERE / "reload.json")
        observed = report["return_decomposition"]["cumulative"]
        self.assertEqual(
            {"points": GRID, **observed},
            report["fields"]["plastic_dissipation"]["by_stage"]["return"],
        )
        old = read(HERE / "reference-volume.json")["fields"]["plastic_dissipation"][
            "by_stage"
        ]["return"]
        self.assertLess(old["cosine"], 0)
        self.assertAlmostEqual(observed["cosine"], 0.8455571822)
        for key in ("coarse_norm", "fine_norm"):
            self.assertGreater(observed[key], old[key])

    def test_activation(self):
        check_case()
        self.assertEqual(BEFORE, 5)
        for nl in (b"\n", b"\r\n"):
            before = nl.join((b"header", ANCHOR, b"tail"))
            result = refine(before)
            self.assertEqual(result.splitlines()[0], b"header")
            self.assertEqual(result.splitlines()[-1], b"tail")
            self.assertIn(b"if stage == 5", result)
            self.assertIn(b'.name(), "reload"', result)
            self.assertIn(b"2 * minimum", result)
            self.assertIn(b"(*count).max(floor)", result)
            with self.assertRaises(ValueError):
                refine(result)
        for other in (b"", ANCHOR * 2):
            with self.assertRaises(ValueError):
                refine(other)

    def test_prefix(self):
        record = {
            "complete": True,
            "fields": {str(i): {"first_changed_grid_index": None} for i in range(22)},
        }
        record["fields"]["0"]["first_changed_grid_index"] = BEFORE * GRID
        validate_prefix([b"a"], [b"a"], record)
        record["fields"]["0"]["first_changed_grid_index"] -= 1
        with self.assertRaisesRegex(ValueError, "field difference"):
            validate_prefix([b"a"], [b"a"], record)
        with self.assertRaisesRegex(ValueError, "attempt difference"):
            validate_prefix([b"a"], [b"b"], {"complete": False})

    def test_sensitivity_is_separate(self):
        values = np.zeros((3, 7 * GRID, 32))
        values[:, -2 * GRID :, 0] = np.array([2.0, 3.0, 2.0])[:, None]
        values[:, -GRID:, 0] += np.array([0.0, 0.5, 0.75])[:, None]
        untouched = values.copy()
        series = sensitivity(values)
        self.assertEqual(len(series), 5)
        self.assertLess(series[0]["cosine"], 0)
        self.assertAlmostEqual(series[-1]["cosine"], 1)
        self.assertEqual(series[-1]["observed_order"], 1.0)
        self.assertTrue(all("meets" not in m for m in series))
        np.testing.assert_array_equal(values, untouched)


if __name__ == "__main__":
    unittest.main()
