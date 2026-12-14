"""Keep the intermediate-floor control distinct from the eight improvement checks."""

import copy
import tempfile
import unittest
from pathlib import Path

from closed_audit_pair import OUT, decision, validate
from closed_proposal import (
    CAP,
    LEVELS,
    MID,
    ORIGINAL,
    configuration,
    input_hash,
    read,
    receipt,
    save,
)


class ProposalTests(unittest.TestCase):
    def test_only_change_is_the_closed_recontact_cap(self):
        parent = read(MID)["recontact_75_mid"]
        for n in LEVELS:
            control = configuration(n, "control")
            changed = configuration(n, "capped")
            self.assertEqual(
                input_hash(control), parent["levels"][str(n)]["receipt"]["input.json"]
            )
            rules = changed["settings"]["boundary_refinements"]
            self.assertIs(rules["recontact"].pop("cap_closed_increment"), True)
            self.assertEqual(changed, control)
            self.assertEqual(
                rules["recontact"],
                {"weight_closed_slip": True, "minimum_contact_substeps": n // 16},
            )
        for n, mode in ((128, "control"), (256, "other")):
            with self.assertRaisesRegex(ValueError, "trial"):
                configuration(n, mode)

    def test_reject_unrelated_control_even_with_correct_options(self):
        with tempfile.TemporaryDirectory() as scratch:
            folder = Path(scratch)
            (folder / "fields").mkdir()
            for file in ("fields/manifest.json", "result.json", "dissipation.jsonl"):
                save(folder / file, {})
            save(
                folder / "options.json",
                {
                    "full_field_grid": 256,
                    "dissipation_history": str(folder / "dissipation.jsonl"),
                },
            )
            save(folder / "input.json", configuration(256, "control"))
            with self.assertRaisesRegex(ValueError, "did not reproduce"):
                receipt(folder, 256, "control", "0" * 64)
            with self.assertRaisesRegex(ValueError, "different input"):
                receipt(folder, 256, "capped", "0" * 64)

    def test_pass_is_not_enough_without_all_eight_strict_reductions(self):
        base = read(ORIGINAL)
        self.assertTrue(base["passed"])
        untuned = decision(base, base)
        self.assertEqual(untuned["smaller"], 0)
        self.assertFalse(untuned["candidate"])
        mid = read(MID)["recontact_75_mid"]
        self.assertEqual(mid["verdict"]["passed"], 151)
        result = decision(base, mid)
        self.assertEqual(result["smaller"], 5)
        self.assertFalse(result["candidate"])
        mid["passed"] = True
        with self.assertRaisesRegex(ValueError, "gate"):
            decision(base, mid)

    def test_stop_budget_and_incomplete_level_order_are_not_scored(self):
        base = read(ORIGINAL)
        for kind in ("complete", "within_cap", "attempts"):
            result = copy.deepcopy(base)
            last = result["levels"]["1024"]
            if kind == "attempts":
                last["stages"][3]["attempts"] = CAP + 1
            else:
                last[kind] = False
            with self.assertRaises(ValueError):
                decision(base, result)
            result["passed"] = False
            if kind == "complete":
                del result["verdict"]
            self.assertEqual(
                decision(base, result),
                {"comparison": None, "smaller": None, "candidate": False},
            )
        for key, val in (
            ("cap", CAP + 1),
            ("opening", 1.0),
            ("levels", dict(reversed(list(base["levels"].items())))),
        ):
            with self.assertRaisesRegex(ValueError, "trial"):
                decision(base, {**base, key: val})

    def test_recovered_two_stages_but_return_and_three_reductions_still_fail(self):
        data = read(OUT)
        trial = data["capped"]
        self.assertFalse(trial["passed"])
        self.assertFalse(data["candidate"])
        self.assertEqual(data["smaller"], 5)
        self.assertEqual(trial["verdict"]["passed"], 153)
        self.assertEqual(
            trial["verdict"]["exceptions"], {"plastic_dissipation": ["return"]}
        )
        for stage, row in data["intervals"]["stages"].items():
            self.assertLess(int(row["before"]), 0)
            self.assertEqual(int(row["after"]) > 0, stage != "return")
            for part in ("all_open", "partial"):
                self.assertFalse(any(map(int, row["parts"][part])))
            self.assertGreater(sum(map(int, row["parts"]["closed"])), 0)
            carry = data["carry"]["capped"]["stages"][stage]
            self.assertGreater(carry["since_end_of_recontact"]["cosine"], 0)
            self.assertEqual(carry["cumulative"]["cosine"] > 0, stage != "return")
        self.assertEqual(
            data["paired"]["1024"]["first_difference"],
            {"stage": "recontact", "sample": 234},
        )

    def test_stored_trial_has_verified_controls_and_unchanged_grids(self):
        data = read(OUT)
        validate(data)
        for n, extra in (("256", 0), ("512", -37)):
            pair = data["paired"][n]
            self.assertIsNone(pair["first_difference"])
            self.assertEqual(pair["extra_accepted"], 0)
            self.assertEqual(pair["extra_attempts"], extra)
            self.assertEqual(pair["common_prefix"], 768)
            self.assertIsNone(pair["work_prefix"]["next"])
            a, b = data["control_receipts"][n], data["capped"]["levels"][n]["receipt"]
            for key in ("dissipation.jsonl", "fields/manifest.json"):
                self.assertEqual(a[key], b[key])
        fine = data["paired"]["1024"]
        self.assertEqual(fine["work_prefix"]["same_accepted"], 1008)
        self.assertEqual(
            fine["work_prefix"]["next"],
            {
                "from": 935 / 1024,
                "control": 936 / 1024,
                "capped": 1871 / 2048,
            },
        )
        for key, count, over in (("control", 89, 87), ("capped", 176, 0)):
            self.assertEqual(
                fine["recontact"][key]["after_first_closed_endpoint"],
                {"steps": count, "over_half_base": over},
            )
        for path, value in (
            (("paired", "256", "work_prefix", "same_accepted"), 0),
            (("paired", "256", "common_prefix"), 767),
            (("paired", "512", "extra_attempts"), 0),
            (("control_receipts", "1024", "result.json"), "bad"),
            (("capped", "levels", "1024", "receipt", "input.json"), "bad"),
            (("candidate",), not data["candidate"]),
            (("smaller",), 99),
        ):
            altered = copy.deepcopy(data)
            item = altered
            for key in path[:-1]:
                item = item[key]
            item[path[-1]] = value
            with self.subTest(path=path), self.assertRaises(ValueError):
                validate(altered)
