"""Check displacement, stress and plastic history comparisons across paths."""

import copy
import json
import math
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import slope_pair as pair
import test_section as fixture


class MatchedRelease(unittest.TestCase):
    def test_preconditioner_can_change_but_not_the_budget(self):
        case = {
            "settings": {
                "linear_solver": {
                    "method": "sparse_gmres_ilu0",
                    "options": {
                        "restart": 300,
                        "maximum_iterations": 3000,
                        "pivot_tolerance": 1e-14,
                    },
                }
            }
        }
        other = copy.deepcopy(case)
        options = other["settings"]["linear_solver"]["options"]
        options.update(
            ilut={"fill_limit": 200, "drop_tolerance": 0.001}, ilut_after_restarts=3
        )
        baseline = pair.compatible_case(case)
        self.assertEqual(baseline, pair.compatible_case(other))
        for bad in (True, 0, 10, 500, 1.5):
            options["compensate_after_restarts"] = bad
            with self.assertRaisesRegex(ValueError, "compensation"):
                pair.compatible_case(other)
        options["compensate_after_restarts"] = 3
        self.assertEqual(baseline, pair.compatible_case(other))
        options["coordinate_polish"] = True
        self.assertEqual(baseline, pair.compatible_case(other))
        self.assertEqual(options.pop("compensate_after_restarts"), 3)
        with self.assertRaisesRegex(ValueError, "coordinate polish"):
            pair.compatible_case(other)
        options.pop("coordinate_polish")
        self.assertEqual(options["ilut_after_restarts"], 3)
        options["maximum_iterations"] = 4000
        self.assertNotEqual(baseline, pair.compatible_case(other))
        options["maximum_iterations"] = 900
        with self.assertRaisesRegex(ValueError, "switch"):
            pair.compatible_case(other)
        options["ilut"]["fill_limit"] = False
        with self.assertRaisesRegex(ValueError, "factor"):
            pair.compatible_case(other)
        del options["ilut"]
        with self.assertRaisesRegex(ValueError, "missing ILUT"):
            pair.compatible_case(other)

    def setUp(self):
        f = fixture.Snapshot()
        f.setUp()
        self.addCleanup(f.doCleanups)
        self.f = f
        f.job["binding"]["files_sha256"]["inputs/ground.json"] = "a" * 64
        self.a, self.b = copy.deepcopy(f.runs[0]), copy.deepcopy(f.runs[0])
        self.b["case"]["settings"].update(
            geostatic_aitken=True,
            geostatic_retain_iterate=True,
            tangent_perturbation=1e-7,
        )
        self.b["last_committed"]["displacement_m"][7][2] -= 0.003
        points = self.b["last_committed"]["material_states"]
        points[8]["equivalent_plastic_strain"] = 0.0001
        points[8]["last_return"] = "compression_edge"
        points[9]["effective_stress_compression_positive_kpa"][4] = 2
        for i, (folder, run) in enumerate(((f.a, self.a), (f.b, self.b))):
            f.job["binding"]["nonce"] = str(i)
            f.job["job_id"] = fixture.sec.sha(
                fixture.sec.compact(f.job["binding"]).encode()
            )
            fixture.save(folder / "job.json", f.job)
            run["last_committed"]["applied_nodal_load_kn"] = [0] * 30
            f.write_slot(folder, run, 1)

    def compare(self):
        self.f.write_slot(self.f.b, self.b, 1)
        return pair.assess(self.f.mesh, self.f.a, self.f.b)

    def test_stopped_pair_uses_last_acceptance_and_reports_failed_target(self):
        record = {
            "generation": "stopped",
            "accepted": 1,
            "result_sha256": "7" * 64,
            "progress_sha256": "8" * 64,
        }
        for run in self.a, self.b:
            geo = run["geostatic"]
            geo["failure_reason"] = run["failure_reason"] = (
                "geostatic cutback exhausted: test"
            )
            rejection = dict(fixture.trial(2, False), relative_force_residual=None)
            geo["attempts"].extend([rejection, dict(rejection, progress_to=0.375)])
        f = self.f
        with patch.object(
            pair.sec, "read_failed", side_effect=[(record, self.a), (record, self.b)]
        ):
            data = pair.assess(f.mesh, f.a, f.b, view=True, failed_pair=True)
        result = data["summary"]
        self.assertEqual(result["progress"], 0.25)
        for side in ("baseline", "candidate"):
            row = result[side]
            self.assertEqual(row["final_relative_force"], 1e-10)
            self.assertEqual(row["failed_target"], 0.375)
            self.assertEqual(row["result_sha256"], record["result_sha256"])
            self.assertNotIn("checkpoint_sha256", row)
            # One cutback precedes the accepted load and two follow it.
            self.assertEqual(row["rejected"], 3)
        self.assertIn("停止前の最終受理状態", pair.render(data).decode())

    def test_failed_mode_never_falls_back_to_a_checkpoint(self):
        f = self.f
        with self.assertRaises((ValueError, FileNotFoundError)):
            pair.assess(f.mesh, f.a, f.b, failed_pair=True)
        with self.assertRaisesRegex(ValueError, "only pair"):
            pair.export(
                f.mesh, f.a, f.b, f.root / "x.html", failed_pair=True, also=[(f.a, f.b)]
            )

    def test_weighted_shear_and_last_return(self):
        result = self.compare()
        self.assertAlmostEqual(
            result["displacement_mm"]["difference_rms"], 3 / math.sqrt(10)
        )
        self.assertAlmostEqual(result["displacement_mm"]["relative_to_baseline"], 0.75)
        points = self.a["integration_points"]
        stress = result["effective_stress_kpa"]
        self.assertEqual(stress["largest_difference"]["index"], 9)
        self.assertAlmostEqual(stress["largest_difference"]["norm"], 2 * math.sqrt(2))
        self.assertAlmostEqual(
            stress["difference_rms"], math.sqrt(8 * points[9]["weight_m3"])
        )
        strain = result["plastic_microstrain"]["largest_difference"]
        self.assertEqual((strain["index"], strain["norm"]), (8, 100))
        diff = result["last_return_differences"]
        self.assertAlmostEqual(diff["volume_fraction"], points[8]["weight_m3"])
        self.assertEqual(diff["counts"], {"elastic -> compression_edge": 1})

    def test_zero_denominator_and_identical_comparison(self):
        f = self.f
        result = pair.assess(f.mesh, f.a, f.a)
        self.assertEqual(result["last_return_differences"]["counts"], {})
        self.assertEqual(result["effective_stress_kpa"]["relative_to_baseline"], 0)
        x = np.zeros((1, 3))
        self.assertIsNone(pair.measure(x, x + 1, None, x)["relative_to_baseline"])

    def test_different_fraction_or_applied_load(self):
        self.b["last_committed"]["applied_nodal_load_kn"][0] = 1
        with self.assertRaisesRegex(ValueError, "different applied"):
            self.compare()
        self.b["last_committed"]["applied_nodal_load_kn"][0] = 0
        self.b["geostatic"]["progress"] = 0.5
        self.b["geostatic"]["attempts"][-1]["progress_to"] = 0.5
        self.b["last_committed"]["stage_progress"] = 0.5
        with self.assertRaisesRegex(ValueError, "release fractions"):
            self.compare()

    def test_different_tolerance_seed_and_quadrature(self):
        original = self.b
        for tweak, reason in (
            (
                lambda r: r["case"]["settings"].update(relative_force_tolerance=1e-6),
                "tolerances",
            ),
            (lambda r: r["geostatic"]["seed"].update(stage_index=9), "ground or seed"),
            (lambda r: r["integration_points"].reverse(), "point order"),
        ):
            self.b = copy.deepcopy(original)
            tweak(self.b)
            with self.assertRaisesRegex(ValueError, reason):
                self.compare()

    def test_safe_output_and_recheck(self):
        f = self.f
        output = f.root / "out.json"
        expected = pair.export(f.mesh, f.a, f.b, output)
        self.assertEqual(json.loads(output.read_bytes()), expected)
        self.assertEqual(pair.export(f.mesh, f.a, f.b, output, True), expected)
        for path in (output, f.a / "another.json"):
            with self.assertRaises(ValueError):
                pair.export(f.mesh, f.a, f.b, path)
        output.write_bytes(b"{}")
        with self.assertRaisesRegex(ValueError, "different comparison"):
            pair.export(f.mesh, f.a, f.b, output, True)

    def test_same_point_differences_and_embedded_data(self):
        f = self.f
        # Separate peaks at different integration points have the same value.
        self.b["last_committed"]["material_states"][4]["equivalent_plastic_strain"] = 0
        self.b["last_committed"]["material_states"][5]["equivalent_plastic_strain"] = (
            0.0015
        )
        f.write_slot(f.b, self.b, 1)
        out = f.root / "view.html"
        summary = pair.export(f.mesh, f.a, f.b, out)
        self.assertEqual(pair.export(f.mesh, f.a, f.b, out, True), summary)
        data = json.loads(
            out.read_text(encoding="utf8").split('id="data">')[1].split("</script>")[0]
        )
        self.assertEqual(data["summary"], summary)
        self.assertEqual(data["peaks"][1], [[1500], [4]])
        self.assertEqual(data["changed"], [1])
        self.assertEqual(data["peaks"][0][1], [7])
        self.assertEqual(data["peaks"][2][1], [9])
        self.assertNotIn(
            b"</script><script>bad()", pair.render({"x": "</script><script>bad()"})
        )

    def test_recorded_peak_values_and_indices(self):
        path = Path(__file__).with_name("pair-70.html")
        data = json.loads(
            path.read_text(encoding="utf8").split('id="data">')[1].split("</script>")[0]
        )
        summary = json.loads(path.with_suffix(".json").read_bytes())
        self.assertEqual(data["summary"], summary)
        self.assertEqual(path.read_bytes(), pair.render(data))
        self.assertEqual(summary["progress"], 0.703125)
        self.assertEqual(
            sum(data["changed"]), summary["last_return_differences"]["count"]
        )
        for field, (maxima, ids) in zip(
            ("displacement_mm", "plastic_microstrain", "effective_stress_kpa"),
            data["peaks"],
            strict=True,
        ):
            self.assertEqual(len(ids), 4800)
            peak = summary[field]["largest_difference"]
            self.assertAlmostEqual(peak["norm"], max(maxima))
            self.assertEqual(ids[maxima.index(max(maxima))], peak["index"])


if __name__ == "__main__":
    unittest.main()
