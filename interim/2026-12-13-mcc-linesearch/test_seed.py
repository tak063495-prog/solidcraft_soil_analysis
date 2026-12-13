import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from batch import HERE, ORDER, inputs, sha
from seed import ORIGINAL, change
from seed_check import seeds
from tangents import WIDTHS
from test_partitions import example, stored


class SeedStudy(unittest.TestCase):
    def test_changes_only_expected_loop_and_failure(self):
        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            (directory / "src").mkdir()
            source = directory / "src/mcc_midpoint.rs"
            source.write_text("unrelated", encoding="utf8")
            with self.assertRaisesRegex(ValueError, "unexpected"):
                change(directory)
            source.write_text("for _ in 0..40 {\n" + ORIGINAL + "\n}", encoding="utf8")
            change(directory)
            updated = source.read_text(encoding="utf8")
            self.assertIn("for iteration in 0..40", updated)
            self.assertIn("iteration == 0 && correction[7] < 0.", updated)
            with self.assertRaisesRegex(ValueError, "unexpected"):
                change(directory)

    def test_success_preserved(self):
        case, row = example()
        direct = {k: v for k, v in row.items() if k not in ("index", ORDER)}
        previous = {1: [row]}
        with self.assertRaisesRegex(ValueError, "primal mismatch"):
            seeds([(case, None)], previous, [row], [dict(direct, error="bad")])
        with self.assertRaisesRegex(ValueError, "changed successful"):
            seeds([(case, None)], previous, [{**row, ORDER: [2] * 36}], [direct])
        _, result = seeds(
            [(case, "failed")],
            previous,
            [{"error": "still stopped", "index": 0}],
            [{"error": "still stopped"}],
        )
        self.assertEqual(result["errors"], {"test": "still stopped"})

    def test_initial_guess_diagnostic(self):
        data = stored("seed-assessment.json")
        self.assertEqual(
            data["manifest_sha256"], stored("comparison.json")["manifest_sha256"]
        )
        self.assertEqual(data["unchanged"], 736)
        self.assertEqual(data["recovered_by_point"], {"351": 106, "272": 6})
        self.assertEqual(data["errors"], {})
        errors = data["maximum_relative_to_64"]
        self.assertAlmostEqual(errors["stress"]["value"], 0.10956291603)
        self.assertAlmostEqual(errors["pc"]["value"], 0.02639972187)
        self.assertAlmostEqual(errors["tangent"]["value"], 0.42550315142)
        stops = [item["id"] for item, reason in inputs() if reason]
        for h, row in zip(WIDTHS, data["differences"], strict=True):
            self.assertEqual(row["width"], h)
            self.assertEqual(row["failed"], {})
            self.assertEqual(row["plastic_count_changes"], [])
            self.assertEqual(row["evaluated"], 112)
            self.assertEqual(row["both"], 0 if h == 2e-7 else 112)
            self.assertEqual(row["unmet_ids"], stops if h == 2e-7 else [])

    def test_recorded_residuals(self):
        report = stored("equations.json")
        self.assertEqual(
            report["comparison_sha256"], sha(HERE / "seed-assessment.json")
        )
        self.assertEqual(report["count"], 112)
        self.assertEqual(report["independent_below_tolerance"], 112)
        self.assertEqual(
            [row["id"] for row in report["cases"]],
            [item["id"] for item, reason in inputs() if reason],
        )
        for name, value in report["maxima"].items():
            self.assertEqual(value, max(row[name] for row in report["cases"]))
        for name, value in report["minima"].items():
            self.assertEqual(value, min(row[name] for row in report["cases"]))
            self.assertGreater(value, 0)
        self.assertLessEqual(report["maxima"]["systems"], 7)
        self.assertLess(report["maxima"]["jacobian_change"], 1e-12)
        self.assertLess(report["maxima"]["state_change"], 1e-15)
        self.assertLess(report["maxima"]["independent_norm"], 1e-12)

    def test_worst_stress_sample(self):
        from equations import validate_one

        rows = [
            json.loads(line)
            for line in (HERE / "sample.jsonl").read_bytes().splitlines()
        ]
        i = rows[0]["index"]
        case = [item for item, reason in inputs() if reason][i]
        self.assertEqual(
            case["id"],
            stored("seed-assessment.json")["maximum_relative_to_64"]["stress"]["id"],
        )
        self.assertEqual(
            validate_one(iter(rows), i, case, rows[-1]),
            stored("equations.json")["cases"][i],
        )
        with self.assertRaisesRegex(ValueError, "expected candidate"):
            validate_one(iter(rows[:6] + rows[35:]), i, case, rows[-1])
        reset = next(r for r in rows if r["event"] == "system" and r["iteration"] == 1)
        reset["x"][0] += 1e-8
        with self.assertRaisesRegex(ValueError, "unexpected Newton"):
            validate_one(iter(rows), i, case, rows[-1])

    def test_changed_tangent_or_unknown_is_detected(self):
        from equations import quantify

        rows = [
            json.loads(line)
            for line in (HERE / "sample.jsonl").read_bytes().splitlines()
        ]
        case = rows[0]["input"]
        end = rows[-1]["update"]["state"]
        system = next(r for r in rows if r["event"] == "system" and r["converged"])
        system["jacobian_column_major"][1] += 0.01
        self.assertGreater(quantify(case, system, end)["jacobian_change"], 1e-6)
        system["x"][6] += 0.01
        self.assertFalse(quantify(case, system, end)["meets"])
        system["x"][7] = -0.01
        with self.assertRaisesRegex(ValueError, "invalid plastic"):
            quantify(case, system, end)
