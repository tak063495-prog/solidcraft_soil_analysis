import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from reload_pair import alternate
from reload_pair_audit import common_trial_prefix, stage_verdict
from uniform import HERE, LEVELS, path_case, read, sha


class ReloadPairTests(unittest.TestCase):
    def test_inputs_are_exactly_the_existing_pair(self):
        for n in LEVELS:
            self.assertEqual(alternate(n), path_case("alternate", n, refine_local=True))

        def modified(route, n, **kwargs):
            case = path_case(route, n, **kwargs)
            if route == "alternate":
                case["settings"]["relative_force_tolerance"] = 1.0
            return case

        with (
            patch("reload_pair.path_case", side_effect=modified),
            self.assertRaises(ValueError),
        ):
            alternate(256)

    def test_stage_gate_separate_from_whole_path_score(self):
        result = read(HERE / "reload.json")
        self.assertTrue(stage_verdict(result)["all_passed"])
        old = read(HERE / "reference-volume.json")
        self.assertTrue(old["finite_three_level_gate"])
        self.assertEqual(
            stage_verdict(old),
            {
                "complete": True,
                "all_passed": False,
                "measured": 154,
                "passed": 153,
                "exceptions": {"plastic_dissipation": ["return"]},
            },
        )
        result["levels"]["1024"]["complete"] = False
        with self.assertRaisesRegex(ValueError, "coverage"):
            stage_verdict(result)
        for item in result["fields"].values():
            del item["by_stage"]["return"]
        self.assertFalse(stage_verdict(result)["all_passed"])

    def test_shared_attempts_stop_before_reverse(self):
        with tempfile.TemporaryDirectory() as folder:
            filename = Path(folder) / "trace.jsonl"
            filename.write_bytes(b"one\ntwo\nthree\nfour\nfive\nsix\n")
            summary = {
                "attempts": 6,
                "trace_sha256": sha(filename),
                "stages": [{"attempts": k} for k in (1, 1, 1, 2, 1)],
            }
            self.assertEqual(len(common_trial_prefix(filename, summary)), 5)
            filename.write_bytes(b"bad\n")
            with self.assertRaisesRegex(ValueError, "trace changed"):
                common_trial_prefix(filename, summary)
