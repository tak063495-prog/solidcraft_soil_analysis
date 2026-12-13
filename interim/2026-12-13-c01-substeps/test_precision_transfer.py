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

    def test_audited_quarter_steps(self):
        reference = read(HERE / "current.json")
        experiment = read(HERE / "precision-transfer.json")
        self.assertEqual(experiment["reference_sha256"], sha(HERE / "current.json"))
        self.assertEqual(
            experiment["driver_sha256"], reference["build"]["driver_sha256"]
        )
        self.assertEqual(experiment["minimum_divisor"], 4)
        self.assertEqual(set(experiment["routes"]), set(ROUTES))
        for route, expected in (
            ("original", (17396, 17498)),
            ("alternate", (16301, 16343)),
        ):
            current = reference["routes"][route]
            row = experiment["routes"][route]
            self.assertEqual(row["common_coordinates"], 1792)
            self.assertEqual(row["meets_on_prefix"], 22)
            self.assertTrue(row["finite_three_level_gate"])
            self.assertEqual(row["original_exceptions"], exceptions(current))
            self.assertEqual(row["observed_exceptions"], exceptions(row))
            self.assertEqual(exceptions(row), exceptions(current))
            self.assertEqual(
                row["fields"]["void"]["by_stage"]["geostatic"],
                current["fields"]["void"]["by_stage"]["geostatic"],
            )
            self.assertEqual(
                tuple(
                    sum(level["attempts"] for level in data["levels"].values())
                    for data in (current, row)
                ),
                expected,
            )
            self.assertEqual(set(row["levels"]), set(map(str, LEVELS)))
            for n, level in row["levels"].items():
                self.assertEqual(
                    level["source_sha256"], current["levels"][n]["source_sha256"]
                )
                self.assertTrue(level["complete"])
                self.assertIsNone(level["stop"])
                self.assertEqual(
                    sum(s["attempts"] for s in level["stages"]), level["attempts"]
                )
                self.assertEqual(level["reassembly"]["measured"], 1792)
                for k, limit in reference["independent_limits"].items():
                    self.assertLessEqual(level["reassembly"]["maxima"][k], limit)
                self.assertEqual(
                    min(
                        x["first_changed_grid_index"]
                        for x in row["changes"][n].values()
                        if x["first_changed_grid_index"] is not None
                    ),
                    519,
                )
        dissipation = experiment["routes"]["original"]["fields"]["plastic_dissipation"][
            "by_stage"
        ]["return"]
        self.assertLess(dissipation["cosine"], -0.43)
        self.assertFalse(dissipation["meets"])
