import copy
import unittest
from pathlib import Path

from root_effect import STAGES, changes, read, sha


class Effect(unittest.TestCase):
    def setUp(self):
        self.folder = Path(__file__).parent
        self.old = read(self.folder / "refined.json")["routes"]["original"]["levels"][
            "1024"
        ]
        self.new = copy.deepcopy(self.old)

    def test_identical(self):
        for row in changes(self.old, self.new).values():
            self.assertEqual(
                row["delta"], {"accepted": 0, "attempts": 0, "rejected": 0}
            )

    def test_reject_altered_source(self):
        for key in ("source_sha256", "input_sha256"):
            with self.assertRaisesRegex(ValueError, "different inputs"):
                changes(self.old, {**self.new, key: "different"})

    def test_incomplete(self):
        self.new["complete"] = False
        with self.assertRaisesRegex(ValueError, "incomplete"):
            changes(self.old, self.new)

    def test_inventory(self):
        self.new["stages"].reverse()
        with self.assertRaisesRegex(ValueError, "inventory"):
            changes(self.old, self.new)

    def test_counts(self):
        self.new["accepted"] -= 1
        with self.assertRaisesRegex(ValueError, "counts"):
            changes(self.old, self.new)

    def test_saved_original(self):
        proof = self.check_saved("original", (8511, 8035))
        self.assertEqual(proof["accepted_crossings"], {"recontact": 32, "return": 32})

    def test_saved_alternate(self):
        proof = self.check_saved("alternate", (8209, 7856))
        self.assertEqual(proof["accepted_crossings"], {"recontact": 32})
        self.assertEqual(
            proof["crossing_observations"],
            {"linear": 101, "quadratic": 25, "interior": 89},
        )
        for stage, row in proof["stages"].items():
            self.assertEqual(
                row["delta"]["attempts"], -47 if stage == "recontact" else 0
            )
        common = read(self.folder / "effect-original1024.json")
        self.assertEqual(common["build_sha256"], proof["build_sha256"])
        self.assertNotEqual(common["input_sha256"], proof["input_sha256"])
        self.assertEqual(
            common["delta"]["plastic_slip"]["recontact_end_delta_m"],
            proof["delta"]["plastic_slip"]["recontact_end_delta_m"],
        )
        self.assertEqual(proof["delta"]["plastic_slip"]["stage"], "recontact")
        self.assertEqual(proof["delta"]["plastic_slip"]["indices"], [4, 0])

    def check_saved(self, route, counts):
        self.old = read(self.folder / "refined.json")["routes"][route]["levels"]["1024"]
        self.new = copy.deepcopy(self.old)
        proof = read(self.folder / f"effect-{route}1024.json")
        self.assertEqual((proof["route"], proof["level"]), (route, 1024))
        self.assertEqual(proof["reference_sha256"], sha(self.folder / "refined.json"))
        self.assertEqual(proof["input_sha256"], self.old["input_sha256"])
        self.assertEqual(set(proof["stages"]), set(STAGES))
        for field in ("accepted", "attempts"):
            for record in self.new["stages"]:
                record[field] = proof["stages"][record["stage"]]["after"][field]
            self.new[field] = sum(s[field] for s in self.new["stages"])
        self.assertEqual(changes(self.old, self.new), proof["stages"])
        self.assertEqual((self.new["attempts"], self.new["accepted"]), counts)
        self.assertLess(proof["force_residual_ratio_max"], 1e-10)
        self.assertLessEqual(proof["maximum_edge_distance"], proof["minimum_increment"])
        for field in ("contact_status", "material_return"):
            self.assertEqual(proof["delta"][field]["mismatches"], 0)
        return proof


if __name__ == "__main__":
    unittest.main()
