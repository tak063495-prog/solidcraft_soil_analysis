import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from reload_pair import alternate
from reload_pair_audit import common_trial_prefix, stage_verdict
from uniform import HERE, LEVELS, path_case, read, sha


class ReloadPairTests(unittest.TestCase):
    def test_both_retained_paths_pass_all_stages(self):
        report = read(HERE / "reload-pair.json")
        first = read(HERE / "reload.json")
        self.assertEqual(report["driver_sha256"], first["driver_sha256"])
        self.assertEqual(report["original_sha256"], sha(HERE / "reload.json"))
        self.assertEqual(report["baseline_sha256"], sha(HERE / "current.json"))
        self.assertEqual(report["original"], stage_verdict(first))
        self.assertEqual(report["alternate"], stage_verdict(report["report"]))
        for route in ("original", "alternate"):
            self.assertTrue(report[route]["all_passed"])
            self.assertEqual(report[route]["passed"], 154)
        self.assertEqual(
            report["shared_prefix_attempts"], {"256": 1949, "512": 2817, "1024": 4820}
        )
        for level in report["report"]["levels"].values():
            self.assertEqual(level["reassembly"]["measured"], 1792)
            self.assertLessEqual(
                level["reassembly"]["maxima"]["force_residual_ratio"], 1e-10
            )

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
