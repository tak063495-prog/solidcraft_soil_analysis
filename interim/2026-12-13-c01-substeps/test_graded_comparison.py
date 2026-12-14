"""Preserve the three-level criterion and the strict, unrounded improvement rule."""

import math
import unittest

from graded_comparison import (
    GRADED,
    HERE,
    NEW,
    PAGE,
    RESULT,
    STAGES,
    change,
    check_graded,
    compare,
    evaluate,
    gaps,
    read,
    render,
)


class GradedComparisonTests(unittest.TestCase):
    def test_75_percent_uses_its_own_baseline_and_grid(self):
        original = read(HERE / "opening-75.json")
        changed = read(HERE / "matched.json")["matched"]
        rows, count = gaps(original, changed)
        self.assertEqual(count, 5)
        self.assertFalse(changed["passed"])
        dispersion = rows["plastic_dissipation"]
        self.assertLess(dispersion["recontact"]["coarse"]["change"], -0.24)
        self.assertGreater(dispersion["common"]["coarse"]["change"], 0.07)
        with self.assertRaisesRegex(ValueError, "opening path"):
            gaps(read(HERE / "partial-12.json"), changed)
        changed["common_coordinates"] -= 1
        with self.assertRaisesRegex(ValueError, "comparison grid"):
            gaps(original, changed)
        changed["common_coordinates"] += 1
        changed["levels"].pop("512")
        with self.assertRaisesRegex(ValueError, "comparison grid"):
            gaps(original, changed)

    def test_strict_change_before_rounding(self):
        self.assertTrue(change(1, math.nextafter(1, 0))["smaller"])
        self.assertFalse(change(1, 1)["smaller"])
        self.assertFalse(change(1, math.nextafter(1, 2))["smaller"])
        for a, b in ((0, 0), (1, -1), (1, math.nan), (math.inf, 3)):
            with self.assertRaisesRegex(ValueError, "invalid reference"):
                change(a, b)

    def test_saved_summary_and_display(self):
        data = evaluate()
        self.assertEqual(read(RESULT), data)
        self.assertEqual(PAGE.read_bytes(), render(data))
        rows = data["cases"]
        self.assertEqual([r["smaller"] for r in rows.values()], [0, 6, 6, 7, 8])
        self.assertEqual([key for key, row in rows.items() if row["candidate"]], [NEW])
        self.assertEqual(rows[NEW]["peak"], 1526)
        self.assertLess(rows[NEW]["max_force_residual_ratio"], 1e-10)
        # Keep the adverse direction and downstream changes visible too.
        graded = rows[NEW]["comparisons"]
        baseline = rows["baseline"]["comparisons"]
        for name, scope in (
            ("reaction", "recontact"),
            ("plastic_dissipation", "common"),
        ):
            self.assertLess(
                graded[name][scope]["cosine"], baseline[name][scope]["cosine"]
            )
        parts = graded["plastic_dissipation"]["common"]["coarse"][
            "squared_contributions"
        ]
        self.assertTrue(all(parts[k] > 0 for k in ("reverse", "reload", "return")))
        for row in rows.values():
            self.assertEqual(row["opened"], [12] * 3)
            self.assertEqual(row["first_closed"], [21] * 3)
            self.assertEqual(
                row["success"], row["common"] == 22 and row["passed"] == 154
            )
            cells = [
                item[pair]
                for metric in row["comparisons"].values()
                for item in metric.values()
                for pair in ("coarse", "fine")
            ]
            self.assertEqual(len(cells), 8)
            self.assertEqual(row["smaller"], sum(cell["change"] < 0 for cell in cells))
            self.assertEqual(
                row["candidate"],
                row["success"] and all(cell["smaller"] for cell in cells),
            )
            for field in row["comparisons"].values():
                for pair in ("coarse", "fine"):
                    item = field["common"][pair]
                    parts = item["squared_contributions"]
                    self.assertEqual(list(parts), list(STAGES))
                    self.assertEqual([parts[k] for k in STAGES[:2]], [0, 0])
                    self.assertAlmostEqual(
                        math.fsum(parts.values()),
                        (1 + item["change"]) ** 2 - 1,
                        places=11,
                    )

    def test_tampered_input_prefix_and_budget(self):
        base = read(HERE / "partial-12.json")
        record = read(GRADED)
        record[NEW]["levels"]["512"]["receipt"]["input.json"] = "other"
        with self.assertRaisesRegex(ValueError, "graded input"):
            check_graded(base, record)
        record = read(GRADED)
        record["comparison"]["256"]["accepted"] += 1
        with self.assertRaisesRegex(ValueError, "control history"):
            check_graded(base, record)
        trial = record[NEW]
        trial["levels"]["1024"]["within_cap"] = False
        with self.assertRaisesRegex(ValueError, "cap exceeded"):
            compare(base, trial)

    def test_inconsistent_stage_and_total(self):
        base = read(HERE / "partial-12.json")
        trial = read(GRADED)[NEW]
        metric = trial["fields"]["reaction"]["common"]
        for pair in ("coarse", "fine"):
            metric[pair + "_norm"] *= 1.01
        with self.assertRaisesRegex(ValueError, "inconsistent stage norms"):
            compare(base, trial)
