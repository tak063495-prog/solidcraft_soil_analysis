import unittest

from fixed_transfer import HERE, LEVELS, NINETY, NINETY_SHA, opening, read, sha
from opening_resume import continuation


class OpeningResume(unittest.TestCase):
    def test_frozen_inputs(self):
        for n in LEVELS:
            file = HERE / "ninety-cases" / f"n{n}.json"
            self.assertEqual(read(file), opening(n))
            self.assertEqual(sha(file), read(NINETY)["levels"][str(n)]["input_sha256"])

    def test_must_resume_from_the_same_accepted_opening(self):
        old = {"progress_to": 0.25, "stage": "open", "accepted": True}
        new = {"progress_from": 0.25, "stage": "open", "accepted": False}
        self.assertEqual(continuation([old], [old, new], 1), 0.25)
        for changed in ({"stage": "shear"}, {"accepted": False}, {"progress_to": 1.0}):
            with self.assertRaises(ValueError):
                continuation([old | changed], [old | changed, new], 1)
        for changed in (
            {"stage": "recontact"},
            {"progress_from": 0.0},
            {"progress_from": 0.26},
        ):
            with self.assertRaises(ValueError):
                continuation([old], [old, new | changed], 1)
        for rows, n in (([old, new], 0), ([old, new], 2), ([old], 1), ([new, new], 1)):
            with self.assertRaises(ValueError):
                continuation([old], rows, n)

    def test_verified_restart(self):
        proof = read(HERE / "opening-resume-256.json")
        self.assertEqual(proof["level"], 256)
        self.assertEqual(proof["opening_sha256"], NINETY_SHA)
        self.assertEqual(proof["parent"]["inherited"], 0)
        self.assertNotEqual(proof["parent"]["id"], proof["child"]["id"])
        self.assertEqual(
            proof["binding"]["inputs/checkpoint.json"],
            proof["parent"]["artifact_sha256"],
        )
        self.assertEqual(
            proof["binding"]["inputs/case.json"], sha(HERE / "ninety-cases/n256.json")
        )
        self.assertEqual(
            proof["binding"]["solver/soil-fem-3d.exe"],
            read(HERE / "production-wet.json")["solver_sha256"],
        )
        self.assertEqual(
            (proof["child"]["inherited"], proof["inherited_accepted"]), (875, 790)
        )
        self.assertEqual(proof["opening_progress"], 0.03428708022741996)
        level = read(NINETY)["levels"]["256"]
        for k in ("attempts", "accepted"):
            self.assertEqual(proof[k], level[k])
        self.assertEqual(
            proof["endpoint_matches"], {"frames": 7, "fields": 154, "scalars": 59374}
        )
