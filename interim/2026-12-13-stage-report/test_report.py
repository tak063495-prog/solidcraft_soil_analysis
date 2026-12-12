"""Regression tests for verified single-file readers and tamper checks."""

import csv
import io
import json
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

import examples_zip
from verify import digest, unpack

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import stage_report as report


class Report(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.copy = ROOT / "docs/stage-report-excavation.html"
        cls.model = unpack(cls.copy)
        cls.audit = json.loads((HERE / "audit.json").read_bytes())

    def test_standalone(self):
        data = self.copy.read_bytes()
        self.assertEqual(report.render(self.model), data)
        self.assertEqual(self.model["schema"], report.SCHEMA)
        self.assertEqual(digest(data), self.audit["掘削"]["report_sha256"])
        self.assertEqual(self.model["result"], self.audit["掘削"]["source_sha256"])
        self.assertEqual(len(self.model["frames"]), 4)
        self.assertNotIn("href=", self.model["bodies"])
        for key in (
            b"file://",
            b"localhost",
            b"soil-fem-3d.exe",
            b"run.log",
            b"accepted-stage-run.json",
            b"ground/bodies.json",
        ):
            self.assertNotIn(key, data)

    def test_nested_markup_does_not_close_outer_script(self):
        label = "</script><script>alert(0)</script>"
        body = report.render({"name": label}).decode()
        self.assertNotIn(label, body)
        self.assertIn("\\u003c/script>", body)
        with self.assertRaises(ValueError):
            report.render({"name": float("nan")})

    def test_tables(self):
        csvs = self.model["csv"]
        self.assertEqual(set(csvs), {"stage-summary.csv", "stage-bodies.csv"})
        records = csv.DictReader(io.StringIO(csvs["stage-summary.csv"]))
        for frame, row in zip(self.model["frames"], records, strict=True):
            for k, x in row.items():
                self.assertEqual(frame[k], float(x))
        self.assertGreater(
            self.model["frames"][0]["active_elements"],
            self.model["frames"][-1]["active_elements"],
        )
        self.assertEqual(
            [p["label"] for p in self.model["pages"]],
            ["断面図", "応力経路", "測線 1", "測線 2", "試行履歴"],
        )

    def test_all_reports(self):
        self.assertEqual(len(self.audit), 7)
        self.assertEqual(sum(r["frames"] for r in self.audit.values()), 40)
        self.assertEqual(sum(1 + len(r["sections"]) for r in self.audit.values()), 39)
        for job in self.audit.values():
            self.assertLess(job["max_absolute_displacement_difference_mm"], 4e-15)
            self.assertEqual(len(job["sections"]), len(set(job["sections"])))
            self.assertIn("試行履歴", job["sections"])
            self.assertIn("断面図", job["sections"])

    def test_only_verified_pages_can_be_embedded(self):
        raw = self.copy.read_bytes()
        name = self.copy.name
        self.assertEqual(
            report.checked(self.copy.parent, name, {name: digest(raw)}), raw.decode()
        )
        with self.assertRaisesRegex(ValueError, "changed report source"):
            report.checked(self.copy.parent, name, {name: digest(raw + b"\n")})

    def test_zip_checks_bytes_and_only_includes_selected_examples(self):
        case = [c for c in examples_zip.CASES if c[0] == "掘削"]
        with TemporaryDirectory() as temp, patch.object(examples_zip, "CASES", case):
            folder = Path(temp)
            src = folder / "掘削.html"
            out = folder / "施工例.zip"
            data = self.copy.read_bytes()
            src.write_bytes(data.replace(b"\n", b"\r\n"))
            with self.assertRaisesRegex(ValueError, "unverified sample"):
                examples_zip.write_zip(folder, out)
            self.assertFalse(out.exists())
            src.write_bytes(data)
            (folder / "private.html").write_bytes(b"excluded")
            examples_zip.write_zip(folder, out)
            with ZipFile(out) as archive:
                self.assertEqual(archive.namelist(), ["index.html", "excavation.html"])
                self.assertEqual(archive.read("excavation.html"), data)
                index = archive.read("index.html").decode()
                self.assertIn('href="excavation.html"', index)
                self.assertIn("4 工程", index)
                self.assertEqual(index.count("<circle "), 4)
                maximum = max(f["max_total_norm_mm"] for f in self.model["frames"])
                self.assertIn(f"{maximum:.4g} mm", index)
            with self.assertRaises(FileExistsError):
                examples_zip.write_zip(folder, out)

    def test_exclusive_creation_and_repeatable_check(self):
        with (
            TemporaryDirectory() as temp,
            patch.object(report, "collect", return_value=self.model),
        ):
            job = Path(temp)
            out = job / "施工結果.html"
            self.assertEqual(report.generate(job, out), (4, 6))
            self.assertEqual(report.generate(job, out, check=True), (4, 6))
            with self.assertRaisesRegex(ValueError, "new output"):
                report.generate(job, out)
            out.write_bytes(out.read_bytes() + b" ")
            with self.assertRaisesRegex(ValueError, "differs"):
                report.generate(job, out, check=True)
            with self.assertRaisesRegex(ValueError, "HTML"):
                report.generate(job, job / "output.txt")

    def test_foreign_review_is_rejected(self):
        with TemporaryDirectory() as temp, patch.object(report.stress, "generate"):
            p = Path(temp)
            (p / "stress.json").write_text(
                json.dumps({"review_sha256": "a", "result_sha256": "b"})
            )
            for a, b in (("other", "b"), ("a", "other")):
                with self.assertRaisesRegex(ValueError, "different stage review"):
                    report.supplement(p, p, "stress", b, a, 0)
