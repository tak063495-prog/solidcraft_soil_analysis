import csv
import json
import tempfile
import unittest
from pathlib import Path

from export_cases import LEVELS, PATHS, build, bundle, export
from fixed_transfer import case, opening
from mid_reclosure import midpoint


class ExportCases(unittest.TestCase):
    def test_export_all_inputs_and_protect_existing_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "cases"
            self.assertEqual(export(dest, False), 12)
            self.assertEqual(export(dest, True), 12)
            with self.assertRaises(FileExistsError):
                export(dest, False)
            with (dest / "cases.csv").open(encoding="utf8", newline="") as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(len(rows), 12)
            self.assertEqual(len({r["input_sha256"] for r in rows}), 12)
            for r in rows:
                self.assertEqual(
                    int(r["accepted"]) + int(r["rejected"]), int(r["attempts"])
                )
                self.assertEqual(len(r["report_sha256"]), 64)
            path = dest / "original-n512.json"
            path.write_bytes(b"changed")
            with self.assertRaises(ValueError):
                export(dest, True)
            self.assertEqual(path.read_bytes(), b"changed")

    def test_every_route_matches_the_original_generator(self):
        files = bundle()
        for n in LEVELS:
            for route in PATHS:
                if route == "opening-80":
                    expected = midpoint(n)
                elif route == "opening-90":
                    expected = opening(n)
                else:
                    expected = case(route, n)
                self.assertEqual(json.loads(files[f"{route}-n{n}.json"]), expected)
        with self.assertRaises(ValueError):
            build("original", 256, {"input_sha256": "0" * 64})
