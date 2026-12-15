"""Protect the reference, offline display, and machine-readable C-01 data."""

import csv
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from loading_view import (
    NAMES,
    OUT,
    PAGE,
    TEMPLATE,
    catalog,
    describe,
    parent,
    read,
    render,
)
from verify_loading_view import COLUMNS, check_csv


class LoadingView(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = catalog(read(OUT))

    def test_archive_and_payload(self):
        data = self.data
        self.assertEqual(list(data["cases"]), list(NAMES))
        self.assertEqual(len(data["fields"]), 22)
        self.assertEqual(len(data["stages"]), 8)
        self.assertEqual(PAGE.read_bytes(), render(data))
        prefix, suffix = TEMPLATE.read_text(encoding="utf8").split("@@DATA@@")
        raw = PAGE.read_text(encoding="utf8").removeprefix(prefix).removesuffix(suffix)
        self.assertEqual(json.loads(raw), data)
        with self.assertRaises(ValueError):
            render({"name": "</script>"})

    def test_history_and_changes(self):
        all_cases = self.data["cases"]
        self.assertEqual(
            catalog(None)["cases"],
            {k: all_cases[k] for k in ("baseline", "middle", "doubled", "capped")},
        )
        original = all_cases["baseline"]
        self.assertEqual(original["total"], 17208)
        self.assertIsNone(original["smaller"])
        self.assertEqual(
            all_cases["capped"]["failures"], [["plastic_dissipation", "return"]]
        )
        for mode, case in all_cases.items():
            with self.subTest(mode=mode):
                self.assertEqual(sum(map(sum, case["attempts"])), case["total"])
                if "metrics" not in case:
                    self.assertFalse(case["candidate"])
                    continue
                self.assertEqual(len(case["gaps"]), 8)
                for metric, stage, pair, old, new, fraction, smaller in case["gaps"]:
                    key = pair + "_norm"
                    self.assertEqual(old, original["metrics"][metric][stage][key])
                    self.assertEqual(new, case["metrics"][metric][stage][key])
                    self.assertAlmostEqual(fraction, (new - old) / old)
                    self.assertEqual(smaller, new < old)

    def test_stopped_history_is_unscored(self):
        old = parent()["capped"]
        changed = parent()["capped"]
        level = changed["levels"]["1024"]
        level["complete"] = False
        level["stop"] = "return"
        level["stages"][-1]["last_accepted"] = 0.9998
        del changed["verdict"]
        case = describe("floor", changed, old)
        self.assertFalse(case["complete"])
        self.assertFalse(case["candidate"])
        self.assertEqual(case["gaps"], [])
        self.assertNotIn("metrics", case)

    def test_csv_rejects_missing_duplicate_or_rounded_records(self):
        case = self.data["cases"]["baseline"]
        cell = case["metrics"]["reaction"]["common"]
        subset = {"cases": {"baseline": {"metrics": {"reaction": {"common": cell}}}}}
        row = [
            "baseline",
            "reaction",
            "common",
            cell["coarse_norm"],
            cell["fine_norm"],
            cell["cosine"],
            "",
            "",
            "true",
        ]
        with TemporaryDirectory() as folder:
            path = Path(folder) / "check.csv"
            for content, valid in (
                ([row], True),
                ([], False),
                ([row, row], False),
                ([row[:3] + [round(row[3], 6)] + row[4:]], False),
            ):
                with path.open("w", newline="", encoding="utf8") as f:
                    csv.writer(f).writerows([COLUMNS, *content])
                if valid:
                    self.assertEqual(check_csv(path, subset), 1)
                else:
                    with self.assertRaises(ValueError):
                        check_csv(path, subset)
