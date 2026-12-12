import unittest
from pathlib import Path

from precision_transfer import destination, exceptions, proposed
from uniform import HERE, LEVELS, ROUTES, original, path_case, read, sha


class PrecisionTransferTests(unittest.TestCase):
    def test_controlled_minimum_for_six_paths(self):
        paths = set()
        controls = read(HERE / "current.json")["routes"]
        for route in ROUTES:
            for n in LEVELS:
                trial = proposed(route, n)
                trial["settings"]["minimum_increment"] *= 4
                self.assertEqual(trial, path_case(route, n, refine_local=True))
                control = controls[route]["levels"][str(n)]
                self.assertEqual(sha(original(route, n)), control["source_sha256"])
                paths.add(destination(Path("runs"), route, n))
        self.assertEqual(len(paths), 6)
        self.assertEqual(
            exceptions(controls["original"]),
            {"void": ["geostatic"], "plastic_dissipation": ["return"]},
        )
        self.assertEqual(exceptions(controls["alternate"]), {"void": ["geostatic"]})

    def test_no_missing_stages_counted_as_passed(self):
        result = {
            "fields": {
                "field": {"by_stage": {"one": {"meets": True}, "two": {"meets": False}}}
            }
        }
        self.assertEqual(exceptions(result), {"field": ["two"]})
        with self.assertRaisesRegex(ValueError, "unplanned"):
            destination(Path("runs"), "original", 125)
