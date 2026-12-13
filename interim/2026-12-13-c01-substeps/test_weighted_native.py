"""Check the benchmark linkage without solving or opening any private run."""

import hashlib
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from weighted_native import LEVELS, inputs, save, verify


class WeightedNative(unittest.TestCase):
    def test_three_native_receipts_match_the_study(self):
        directory = Path(__file__).resolve().parent
        drivers = set()
        for n in LEVELS:
            case, reference = inputs(n)
            raw = (json.dumps(case, indent=2, allow_nan=False) + "\n").encode()
            receipt = json.loads((directory / f"weighted-native-{n}.json").read_bytes())
            drivers.add(receipt["driver_sha256"])
            self.assertEqual(receipt["input_sha256"], hashlib.sha256(raw).hexdigest())
            self.assertEqual(receipt["level"], n)
            self.assertEqual((receipt["samples"], receipt["fields"]), (1792, 22))
            for key in ("attempts", "accepted", "result_sha256", "dissipation_sha256"):
                self.assertEqual(receipt[key], reference[key])
        self.assertEqual(len(drivers), 1)

    def test_option_is_the_only_input_change(self):
        for n in LEVELS:
            with self.subTest(n=n):
                case, reference = inputs(n)
                flags = case["settings"]["boundary_refinements"]["recontact"]
                self.assertIs(flags.pop("weight_closed_slip"), True)
                raw = (json.dumps(case, indent=2, allow_nan=False) + "\n").encode()
                self.assertEqual(
                    hashlib.sha256(raw).hexdigest(), reference["input_sha256"]
                )
                self.assertEqual(reference["fields"]["count"], 7 * 256)
                self.assertEqual(len(reference["fields"]["fields"]), 22)

    def test_reject_unweighted_run_and_changed_results(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)
            config, reference = inputs(256)
            save(path / "input.json", config)
            result = {"complete": True, "stages": reference["stages"]}
            result["stages"][3]["attempts"] += 1
            save(path / "result.json", result)
            with self.assertRaisesRegex(ValueError, "stage results"):
                verify(path, 256)
            del config["settings"]["boundary_refinements"]["recontact"][
                "weight_closed_slip"
            ]
            other = path / "other"
            other.mkdir()
            save(other / "input.json", config)
            with self.assertRaisesRegex(ValueError, "configuration"):
                verify(other, 256)


if __name__ == "__main__":
    unittest.main()
