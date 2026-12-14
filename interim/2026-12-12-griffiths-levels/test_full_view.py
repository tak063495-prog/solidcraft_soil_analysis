"""Keep the offline full-width comparison bound to the checked load sequence."""

import copy
import tempfile
import unittest
from pathlib import Path

from audit_level import HERE
from fine_history import PAGE as HALF_PAGE
from fine_history import embedded
from full_view import PAGE, build, extend, material_record, render, verify_record
from secant_path import read


class HistoryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.n = sum(
            p.stem.removeprefix("fine-full-").isdigit()
            for p in HERE.glob("fine-full-*.json")
        )
        cls.data = build(cls.n, (HERE / "fine-full-end.json").is_file())
        cls.d = read(HERE / "fine-full-1.json")

    def test_offline_view_is_reproducible(self):
        self.assertEqual(PAGE.read_bytes(), render(self.data))
        first = self.data["frames"][0]
        self.assertTrue(first["same_steps"])
        self.assertIsNotNone(first["half"])
        self.assertIsNone(first["metrics"])
        self.assertEqual(first["gravity"], 0.25)
        self.assertEqual(len(self.data["xz"]), 3321)
        self.assertEqual(sum(v > 0 for v in self.data["reference"]), 661)
        third = self.data["frames"][2]
        self.assertEqual((third["accepted"], third["rejected"]), (24, 2))
        self.assertEqual(third["gravity"], 87 / 128)
        self.assertAlmostEqual(third["plastic"], 0.503003317855)
        self.assertTrue(third["same_steps"])
        self.assertIsNone(third["metrics"])
        self.assertIsNone(third["peak"]["witness"])
        self.assertEqual(third["peak"]["rounded_mesh_ceil_pm"], 6624096)

    def test_held_frame_only_is_scored(self):
        frames = self.data["frames"]
        self.assertEqual(len(frames), 9)
        self.assertTrue(all(f["metrics"] is None for f in frames[:-1]))
        last = frames[-1]
        self.assertEqual((last["source"], last["gravity"]), ("final", 1))
        self.assertEqual((last["accepted"], last["rejected"]), (66, 3))
        self.assertTrue(last["same_steps"])
        self.assertLess(last["residual"], 1e-8)
        self.assertEqual(last["peak"]["rounded_mesh_ceil_pm"], 117270120)
        self.assertEqual(last["material"]["integration_points"], 259200)
        self.assertEqual(
            last["material"]["against_reflection"]["return_mismatches"], 156
        )
        self.assertEqual(last["material"]["mirror_in_full"]["return_mismatches"], 0)
        self.assertEqual(last["metrics"]["five_percent_verdict"], "pass")
        self.assertTrue(last["metrics"]["depth_variation_passed"])
        self.assertTrue(last["metrics"]["maximum_displacement_error_passed"])

    def test_same_load_comparisons_after_step_reductions(self):
        for i, floor_pm, upper_pm, prism in [
            (4, 6977830, 6977833, None),
            (5, 10646869, 10646872, 419),
            (6, 15319927, 15319930, 419),
        ]:
            with self.subTest(generation=i):
                frame = self.data["frames"][i - 1]
                self.assertEqual(frame["gravity"], (63 + i * 8) / 128)
                self.assertEqual((frame["accepted"], frame["rejected"]), (8 * i, 2))
                self.assertTrue(frame["same_steps"])
                self.assertIsNotNone(frame["half"])
                self.assertIsNone(frame["metrics"])
                peak = frame["peak"]
                self.assertEqual(peak["nominal_floor_pm"], floor_pm)
                self.assertEqual(peak["rounded_mesh_ceil_pm"], upper_pm)
                self.assertEqual((peak["witness"] or {}).get("prism"), prism)

    def test_budget_limited_peak_keeps_the_entire_interval(self):
        seventh = self.data["frames"][6]
        self.assertEqual(seventh["gravity"], 119 / 128)
        self.assertTrue(seventh["same_steps"])
        self.assertIsNone(seventh["metrics"])
        peak = seventh["peak"]
        self.assertEqual(peak["bisections"], 4096)
        self.assertEqual(peak["witness"]["prism"], 1057)
        self.assertEqual(peak["nominal_floor_pm"], 18507713)
        self.assertEqual(peak["nominal_ceil_pm"], 18507722)
        self.assertEqual(peak["rounded_mesh_ceil_pm"], 18507724)
        extra = seventh["selective"]
        self.assertEqual(extra["bounds_sha256"], seventh["bound_audit"])
        self.assertEqual(extra["intersection"]["rounded_mesh_ceil_pm"], 18507716)
        self.assertNotIn("selective", self.data["frames"][5])

    def test_same_gravity_path_can_have_different_material_subdivisions(self):
        frame = self.data["frames"][7]
        self.assertEqual(frame["gravity"], 127 / 128)
        self.assertEqual((frame["accepted"], frame["rejected"]), (64, 2))
        self.assertTrue(frame["same_steps"])
        self.assertIsNone(frame["metrics"])
        self.assertEqual(frame["peak"]["rounded_mesh_ceil_pm"], 81635174)
        self.assertIsNone(frame["peak"]["witness"])
        info = read(HERE / "fine-full-8.json")
        self.assertEqual(info["reference_three"], info["all_five"])
        self.assertEqual(info["reference_three"]["reference_node"], 102)
        self.assertAlmostEqual(
            info["at_same_load"]["maximum"]["mm"], 0.000833721835, places=11
        )
        self.assertLess(info["mirror_difference"]["mm"], 1e-13)
        steps = read(HERE / "fine-full-8.steps.json")
        self.assertEqual(steps["matched_attempts"], 66)
        self.assertIsNone(steps["first_different_step"])
        last = steps["iteration_differences"][-1]
        self.assertEqual(last["target"], frame["gravity"])
        self.assertEqual(
            [last[k]["max_partitions"] for k in ("full", "half")], [76, 138]
        )
        self.assertEqual([last[k]["solves"] for k in ("full", "half")], [32, 33])

    def test_material_data_must_agree_with_both_solutions(self):
        case = self.data["frames"][7]
        self.assertNotIn("material", self.data["frames"][5])
        audit = read(HERE / "fine-full-8.json")
        history = embedded(HALF_PAGE)["frames"][7]
        report = case["material"]
        self.assertEqual(report["against_reflection"]["return_mismatches"], 190)
        material_record(report, case["audit"], audit, history)
        for field in (
            "positive_only_full",
            "max_stress_component_kpa",
            "work_signed_difference_kn_m",
        ):
            bad = copy.deepcopy(report)
            bad["against_reflection"][field] += 1
            with self.assertRaises(ValueError):
                material_record(bad, case["audit"], audit, history)
        with self.assertRaisesRegex(ValueError, "material comparison"):
            material_record(report, self.data["frames"][6]["audit"], audit, history)

    def test_previous_checkpoint_cannot_be_replaced_by_another_path(self):
        third = read(HERE / "fine-full-3.json")
        fourth = read(HERE / "fine-full-4.json")
        for path in ("accepted", "rejected"):
            changed = copy.deepcopy(fourth)
            if path == "accepted":
                changed["full"][path][1] -= 1 / 4096
            else:
                changed["full"][path][0][1] -= 1 / 4096
            with self.assertRaisesRegex(ValueError, "discontinuous"):
                verify_record(changed, 4, third)

    def test_wrong_job_incomplete_force_or_early_score_rejected(self):
        for change in ("source", "force", "score", "reflection"):
            with self.subTest(change=change):
                d = copy.deepcopy(self.d)
                if change == "source":
                    d["full"]["source"]["job_id"] = "other"
                elif change == "force":
                    d["full"]["measured"]["relative_force"] = 1.1e-8
                elif change == "score":
                    d["full_displacement_metrics"] = {"five_percent_verdict": "pass"}
                else:
                    d["independent_full_width_solve"] = False
                with self.assertRaises(ValueError):
                    verify_record(d, 1)

    def test_append_rejects_stale_or_changed_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "history.html"
            first = {**self.data, "frames": self.data["frames"][:1]}
            path.write_bytes(render(first))
            with self.assertRaisesRegex(ValueError, "prefix"):
                extend(path, first)
            full = {**self.data, "frames": [*first["frames"], {"source": 2}]}
            extend(path, full)
            self.assertEqual(render(full), path.read_bytes())
            original = path.read_bytes() + b" "
            path.write_bytes(original)
            with self.assertRaisesRegex(ValueError, "prefix"):
                extend(path, {**full, "frames": [*full["frames"], {"source": 3}]})
            self.assertEqual(original, path.read_bytes())
