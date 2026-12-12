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
        proof = read(self.folder / "effect-original1024.json")
        self.assertEqual(proof["reference_sha256"], sha(self.folder / "refined.json"))
        self.assertEqual(proof["input_sha256"], self.old["input_sha256"])
        self.assertEqual(set(proof["stages"]), set(STAGES))
        for field in ("accepted", "attempts"):
            for record in self.new["stages"]:
                record[field] = proof["stages"][record["stage"]]["after"][field]
            self.new[field] = sum(s[field] for s in self.new["stages"])
        self.assertEqual(changes(self.old, self.new), proof["stages"])
        self.assertEqual((self.new["attempts"], self.new["accepted"]), (8511, 8035))
        self.assertEqual(proof["accepted_crossings"], {"recontact": 32, "return": 32})
        self.assertLessEqual(proof["maximum_edge_distance"], proof["minimum_increment"])
        for field in ("contact_status", "material_return"):
            self.assertEqual(proof["delta"][field]["mismatches"], 0)


if __name__ == "__main__":
    unittest.main()
