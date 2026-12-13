import unittest

import numpy as np
from dissipation_carry import CANDIDATE, FLOOR, NAME, classify, factor
from paired_floor import paired
from recontact_floor import changed
from uniform import HERE, LEVELS, read, sha


class CarriedWork(unittest.TestCase):
    def test_cross_terms_can_reverse_the_sign_despite_aligned_parts(self):
        # Both triples have positively aligned differences. Their cross terms
        # make the sum bend in the opposite direction at the middle level.
        a = np.array([0, 4, 5], dtype=object).reshape(3, 1, 1)
        b = np.array([6, 5, 1], dtype=object).reshape(3, 1, 1)
        z = np.zeros((3, 7, 1), dtype=object)
        data = factor([a, b, z])
        self.assertEqual(
            data["matrix_numerators"],
            [["28", "-112", "0"], ["-7", "28", "0"], ["0", "0", "0"]],
        )
        self.assertEqual(data["dot_numerator"], "-63")
        with self.assertRaisesRegex(ValueError, "integer triples"):
            factor([a, b, z.astype(float)])

    def test_noncontiguous_sign_changes(self):
        self.assertEqual(
            classify(np.array([0, -1, 2, -1, 0])),
            {"negative_samples": 2, "first_negative": 2, "last_negative": 4},
        )

    def test_retained_exceptions_and_inherited_direction(self):
        report = read(HERE / "dissipation-carry.json")
        self.assertEqual(
            report["before"]["recontact_pointwise_dot"]["negative_samples"], 0
        )
        self.assertEqual(
            report["after"]["recontact_pointwise_dot"],
            {"negative_samples": 7, "first_negative": 250, "last_negative": 256},
        )
        self.assertEqual(
            read(FLOOR)["verdict"],
            {
                "complete": True,
                "measured": 154,
                "passed": 151,
                "exceptions": {NAME: ["reverse", "reload", "return"]},
                "all_passed": False,
            },
        )
        for key, f in (("before", CANDIDATE), ("after", FLOOR)):
            data = report[key]
            self.assertEqual(data["source_sha256"], sha(f))
            self.assertEqual(data["recontact_endpoint"]["cosine"] > 0, key == "before")
            self.assertEqual(
                data["matrix_order"],
                ["through_opening", "during_recontact", "since_recontact"],
            )
            raw = read(f)["fields"][NAME]["by_stage"]
            inherited = []
            for stage, values in data["stages"].items():
                self.assertEqual(raw[stage], {"points": 256, **values["cumulative"]})
                products = [[int(x) for x in r] for r in values["matrix_numerators"]]
                self.assertEqual(sum(map(sum, products)), int(values["dot_numerator"]))
                if stage == "recontact":
                    self.assertEqual(products[2], [0, 0, 0])
                    self.assertTrue(raw[stage]["meets"])
                    self.assertIsNone(values["since_end_of_recontact"])
                    continue
                self.assertGreater(products[2][2], 0)
                self.assertTrue(values["since_end_of_recontact"]["meets"])
                self.assertEqual(raw[stage]["meets"], key == "before")
                inherited.append(sum(sum(r[:2]) for r in products[:2]))
            self.assertEqual(len(inherited), 3)
            self.assertEqual(len(set(inherited)), 1)
            self.assertEqual(inherited[0] > 0, key == "before")

    def test_only_the_opening_floor_changes_in_paired_runs(self):
        for n in LEVELS:
            case = paired(n)
            item = case["settings"]["boundary_refinements"]["open"]
            self.assertEqual(item.pop("minimum_contact_substeps"), n // 16)
            self.assertEqual(case, changed(n))
