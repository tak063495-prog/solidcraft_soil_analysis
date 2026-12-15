"""Regression checks for the two opt-in paths, their evidence and unchanged gates."""

import copy
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from closed_loading import (
    CLOSED,
    LEVELS,
    MODES,
    ORIGINAL,
    configuration,
    parent,
    read,
    run,
    settings,
)
from closed_loading_audit import OUT, check_partition, decision, validate, verify_level
from closed_work_gaps import OUT as GAPS


class ClosedLoading(unittest.TestCase):
    def test_control_diff_is_limited_to_closed_stages(self):
        for n in LEVELS:
            control = configuration(n, "capped")
            before = copy.deepcopy(control)
            for mode in MODES:
                config = settings(n, mode)
                ref = config["settings"]["boundary_refinements"]
                for name in CLOSED:
                    expected = {"minimum_contact_substeps": n // 16}
                    if mode == "weighted":
                        expected["weight_closed_slip"] = True
                    self.assertEqual(ref.pop(name), expected)
                ref["reload"] = before["settings"]["boundary_refinements"]["reload"]
                self.assertEqual(config, control)
                self.assertEqual(control, before)
        for level, mode in ((128, "floor"), (1024, "capped")):
            with self.assertRaisesRegex(ValueError, "trial"):
                settings(level, mode)

    def test_wrong_binary_cannot_start(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            with self.assertRaisesRegex(ValueError, "use runs"):
                run(root, ORIGINAL, "floor")
            with (
                patch("closed_loading.ROOT", root),
                self.assertRaisesRegex(ValueError, "different build"),
            ):
                run(root / "runs", ORIGINAL, "floor")
            self.assertEqual(list(root.iterdir()), [])

    def test_existing_levels_and_mechanics(self):
        for ref in (read(ORIGINAL), parent()["capped"]):
            for row in ref["levels"].values():
                verify_level(row)
        original = read(ORIGINAL)["levels"]["256"]
        for change in ("attempts", "accepted", "measured", "points", "peak", "force"):
            row = copy.deepcopy(original)
            check = row["reassembly"]
            if change in ("attempts", "accepted"):
                row[change] += 1
            elif change == "measured":
                check["measured"] -= 1
            elif change == "points":
                check["stages"][1]["points"] -= 1
            elif change == "peak":
                check["maxima"]["force_residual_ratio"] = 0
            else:
                check["stages"][0]["force_residual_ratio"] = 1.1e-10
            with self.subTest(change=change), self.assertRaises(ValueError):
                verify_level(row)

    def test_gap_decomposition_fails_closed_on_mutation(self):
        refs = (read(ORIGINAL), parent()["capped"])
        record = read(GAPS)["work"]
        check_partition(record, refs)
        for which in ("lost", "sign", "scale", "norm"):
            changed = copy.deepcopy(record)
            item = changed["coarse"]["common"]
            if which == "lost":
                del item["parts"]["all_open"]
            elif which == "sign":
                item["levels"][1] = -item["levels"][1]
            elif which == "scale":
                item["denominator_power"] -= 1
            else:
                item["before"] *= 1.1
            with self.subTest(which=which), self.assertRaises(ValueError):
                check_partition(changed, refs)

    def test_existing_capped_path_remains_ineligible(self):
        source = parent()
        trial = source["capped"]
        result = decision(read(ORIGINAL), trial)
        self.assertEqual(result, {k: source[k] for k in result})
        self.assertEqual(result["smaller"], 5)
        self.assertFalse(result["candidate"])
        self.assertEqual(trial["verdict"]["passed"], 153)

    def test_eight_reductions_do_not_override_stage_or_common_failures(self):
        record = read(OUT)
        validate(record)
        for mode, common, per_stage, peak in (
            ("floor", 21, 140, 1521),
            ("weighted", 15, 138, 1607),
        ):
            case = record["cases"][mode]
            trial = case["trial"]
            self.assertEqual(trial["meets_on_prefix"], common)
            self.assertEqual(trial["verdict"]["passed"], per_stage)
            self.assertEqual(case["gate"]["smaller"], 8)
            self.assertFalse(case["gate"]["candidate"])
            self.assertFalse(trial["passed"])
            self.assertEqual(
                max(
                    s["attempts"] for r in trial["levels"].values() for s in r["stages"]
                ),
                peak,
            )
            for by_ref in case["paired"].values():
                for diff in by_ref.values():
                    self.assertEqual(
                        diff["first_difference"], {"stage": "shear", "sample": 1}
                    )
                    self.assertEqual(
                        diff["category_mismatches"],
                        {"contact_status": 0, "material_return": 0},
                    )
            fields = trial["fields"]
            self.assertFalse(fields["elastic_energy"]["common"]["meets"])
            shear = fields["reaction"]["by_stage"]["shear"]
            self.assertGreater(shear["fine_norm"], shear["coarse_norm"])
            for name in ("reverse", "reload", "return"):
                self.assertLess(
                    fields["plastic_dissipation"]["by_stage"][name]["cosine"], 0
                )
            for pair in ("coarse", "fine"):
                entry = case["work"][pair]["recontact"]
                self.assertLess(sum(entry["parts"]["shear"]), entry["total"])
                self.assertLess(entry["total"], 0)

    def test_archive_cannot_substitute_another_result_or_promote_a_failure(self):
        for change in ("driver", "input", "gate", "count", "work", "prefix"):
            record = read(OUT)
            case = record["cases"]["weighted"]
            stamp = case["trial"]["levels"]["512"]["receipt"]
            reference = case["paired"]["256"]["baseline"]
            if change == "driver":
                stamp["driver_sha256"] = "0" * 64
            elif change == "input":
                stamp["input.json"] = record["cases"]["floor"]["trial"]["levels"][
                    "512"
                ]["receipt"]["input.json"]
            elif change == "gate":
                case["gate"]["candidate"] = True
            elif change == "count":
                reference["extra_attempts"] -= 1
            elif change == "work":
                case["work"]["fine"]["recontact"]["total"] += 1
            else:
                reference["common_prefix"] -= 1
            with self.subTest(change=change), self.assertRaises(ValueError):
                validate(record)
