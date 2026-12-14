"""The matched refinement must not alter the loading or dissipation law."""

import unittest

from matched_audit import HERE, LEVELS, NATIVE, PARTIAL_SHA, changes, inputs, read, sha
from native_opening import setup


class MatchedTests(unittest.TestCase):
    def test_mid_changes_only_recontact_on_the_full_path(self):
        for n in LEVELS:
            case, digest = inputs(n, recontact_75_mid=True)
            base, record = setup(n)
            self.assertEqual(record["driver_sha256"], digest)
            rules = case["settings"]["boundary_refinements"]
            self.assertEqual(rules["recontact"]["minimum_contact_substeps"], n // 16)
            rules["recontact"]["minimum_contact_substeps"] = 3 * n // 64
            self.assertEqual(case, base)
            for extra in (
                {"recontact_75": True},
                {"partial_graded": True},
                {"partial_only": "recontact"},
                {"opening_slip": True},
                {"partial_double": True},
            ):
                with self.assertRaisesRegex(ValueError, "mixed experiments"):
                    inputs(n, recontact_75_mid=True, **extra)

    def test_recontact_75_keeps_opening_control(self):
        matched = read(HERE / "matched.json")["matched"]
        self.assertEqual(
            sum("open" in s for s in matched["verdict"]["exceptions"].values()), 7
        )
        for n in LEVELS:
            case, digest = inputs(n, recontact_75=True)
            base, record = setup(n)
            self.assertEqual(digest, record["driver_sha256"])
            self.assertEqual(case["stages"][1]["target_factor"], 0.75)
            rules = case["settings"]["boundary_refinements"]
            self.assertEqual(
                rules["recontact"]["minimum_contact_substeps"], 3 * n // 32
            )
            self.assertTrue(rules["recontact"]["weight_closed_slip"])
            rules["recontact"]["minimum_contact_substeps"] //= 2
            self.assertEqual(case, base)
            for extra in (
                {"opening_slip": True},
                {"partial_graded": True},
                {"partial_only": "recontact"},
                {"partial_double": True},
            ):
                with self.assertRaisesRegex(ValueError, "mixed experiments"):
                    inputs(n, recontact_75=True, **extra)

    def test_graded_changes_only_the_two_floors(self):
        for n in LEVELS:
            base, original = setup(n, partial=True)
            candidate, digest = inputs(n, partial_graded=True)
            self.assertEqual(original["driver_sha256"], digest)
            rules = candidate["settings"]["boundary_refinements"]
            self.assertEqual(rules["open"].pop("minimum_contact_substeps"), 3 * n // 64)
            self.assertEqual(
                rules["recontact"]["minimum_contact_substeps"], 3 * n // 32
            )
            rules["recontact"]["minimum_contact_substeps"] //= 2
            self.assertEqual(candidate, base)
            for extra in (
                {"partial_only": "open"},
                {"partial_double": True},
                {"opening_slip": True},
            ):
                with self.assertRaisesRegex(ValueError, "mixed experiments"):
                    inputs(n, partial_graded=True, **extra)

    def test_partial_factors_are_independent(self):
        for n in LEVELS:
            base, record = setup(n, partial=True)
            both, _ = inputs(n, partial_double=True)
            for stage in ("open", "recontact"):
                single, digest = inputs(n, partial_only=stage)
                self.assertEqual(digest, record["driver_sha256"])
                rules = single["settings"]["boundary_refinements"]
                self.assertEqual(
                    rules[stage], both["settings"]["boundary_refinements"][stage]
                )
                rules[stage] = base["settings"]["boundary_refinements"][stage]
                self.assertEqual(single, base)
            for extra in ({"partial_double": True}, {"opening_slip": True}):
                with self.assertRaisesRegex(ValueError, "mixed experiments"):
                    inputs(n, partial_only="open", **extra)
            with self.assertRaisesRegex(ValueError, "unknown partial stage"):
                inputs(n, partial_only="reload")

    def test_preserve_partial_loading_path_and_ratio(self):
        self.assertEqual(sha(HERE / "partial-12.json"), PARTIAL_SHA)
        for n in LEVELS:
            case, digest = inputs(n, partial_double=True)
            original, record = setup(n, partial=True)
            rules = case["settings"]["boundary_refinements"]
            self.assertEqual(rules["open"].pop("minimum_contact_substeps"), n // 16)
            self.assertEqual(
                rules["recontact"]["minimum_contact_substeps"], 3 * n // 32
            )
            rules["recontact"]["minimum_contact_substeps"] //= 2
            self.assertEqual(case, original)
            self.assertEqual(record["driver_sha256"], digest)
            with self.assertRaisesRegex(ValueError, "mixed experiments"):
                inputs(n, opening_slip=True, partial_double=True)

    def test_opening_slip_alone(self):
        for n in LEVELS:
            case, digest = inputs(n, opening_slip=True)
            original, record = setup(n)
            rules = case["settings"]["boundary_refinements"]
            self.assertIs(rules["open"].pop("weight_closed_slip"), True)
            self.assertEqual(case, original)
            self.assertEqual(record["driver_sha256"], digest)
            self.assertNotIn("minimum_contact_substeps", rules["open"])

    def test_separate_labels(self):
        base = read(HERE / "opening-75.json")
        delta = changes(base, base, label="opening_slip")
        for sections in delta.values():
            for row in sections.values():
                self.assertEqual(set(row), {"original", "opening_slip"})
                self.assertEqual(row["original"], row["opening_slip"])

    def test_one_setting_only(self):
        for n in LEVELS:
            case, digest = inputs(n)
            original, stamp = setup(n)
            rules = case["settings"]["boundary_refinements"]
            self.assertEqual(rules["open"].pop("minimum_contact_substeps"), 3 * n // 64)
            self.assertEqual(case, original)
            self.assertEqual(stamp["driver_sha256"], digest)
            self.assertTrue(rules["recontact"]["weight_closed_slip"])

    def test_level_is_not_a_pass(self):
        report = read(HERE / "matched-256.json")
        self.assertEqual(report["reference"], NATIVE["opening-75.json"])
        self.assertIsNone(report["matched"]["passed"])
        self.assertNotIn("changes", report)
        level = report["matched"]["levels"]["256"]
        self.assertTrue(level["complete"] and level["within_cap"])
        self.assertEqual(len(level["fields"]["fields"]), 22)
        self.assertEqual(level["fields"]["count"], 1792)
        comparison = report["comparison"]["256"]
        self.assertEqual(comparison["accepted"], 680)
        self.assertEqual(comparison["common_prefix"], 512)
        self.assertEqual(comparison["first_difference"], {"stage": "open", "sample": 1})
        self.assertFalse(any(comparison["category_mismatches"].values()))

    def test_compare_all_three_windows(self):
        path = HERE / "opening-75.json"
        self.assertEqual(sha(path), NATIVE[path.name])
        base = read(path)
        delta = changes(base, base)
        for key, sections in delta.items():
            self.assertEqual(set(sections), {"open", "recontact", "common"})
            for name, rows in sections.items():
                self.assertEqual(rows["original"], rows["matched"])
                field = base["fields"][key]
                item = field["common"] if name == "common" else field["by_stage"][name]
                self.assertEqual(rows["matched"]["fine_norm"], item["fine_norm"])
