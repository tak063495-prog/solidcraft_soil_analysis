import unittest

from boundary_cli import checkpoint_count, deterministic, signature, verify_trials
from production_wet import compare
from uniform import HERE, ROOT, read, sha


class BoundaryReplay(unittest.TestCase):
    def test_integrated_history_and_report(self):
        r = read(HERE / "production-wet.json")
        self.assertEqual(r["reference_sha256"], sha(HERE / "boundary-cli-restart.json"))
        self.assertEqual(r["frames"], 7)
        self.assertEqual(r["pages"], 4)
        self.assertEqual(r["report_sha256"], sha(ROOT / "docs/stage-wet-refined.html"))
        self.assertEqual(
            r["matched_history_without_timing_and_binary_sha256"],
            "f9d6ba885911f48f2f34f438768d9e0eba1cf9e2b636ef02b9cf51250e1c771c",
        )
        a = {
            "provenance": {"solver_binary_sha256": "a", "case_sha256": "c"},
            "force": 3,
        }
        b = {
            "provenance": {"solver_binary_sha256": "b", "case_sha256": "c"},
            "force": 3,
        }
        compare(a, b)
        with self.assertRaisesRegex(ValueError, "changed numerical"):
            compare(a, {**b, "force": 4})
        b["provenance"]["case_sha256"] = "d"
        with self.assertRaisesRegex(ValueError, "changed numerical"):
            compare(a, b)

    def test_shipped_example_matches_the_replayed_configuration(self):
        self.assertEqual(
            read(ROOT / "examples/stages-joint-water-refined.json"),
            read(HERE / "boundary-cli-case.json"),
        )

    def test_recorded_cycle_includes_initial_balance_and_all_retries(self):
        data = read(HERE / "boundary-cli-restart.json")
        self.assertEqual(data["input_sha256"], sha(HERE / "boundary-cli-case.json"))
        self.assertEqual(data["frames"], 7)
        self.assertEqual(data["checkpoint_accepted"], 178)
        self.assertEqual(data["checkpoint_progress"], 0.5)
        self.assertEqual(sum(t["accepted"] for t in data["stage_counts"].values()), 482)
        self.assertEqual(sum(t["rejected"] for t in data["stage_counts"].values()), 508)
        self.assertEqual(
            data["stage_counts"]["recontact"], {"accepted": 73, "rejected": 87}
        )
        status = data["endpoint_status_at_all_32_points"]
        self.assertEqual(
            list(status.values()),
            ["stick", "slip", "open", "slip", "slip", "open", "slip"],
        )
        self.assertEqual(
            data["replayed_run_without_elapsed_seconds_sha256"],
            "de5bdc460812f332e429b63eb4d850391940c523661bc8e94bae5c751f3f1cf3",
        )

    def test_omit_timing_not_material_or_linear_results(self):
        a = deterministic(b'{"a":[{"elapsed_seconds":1,"iterations":12}]}')
        b = deterministic(b'{"a":[{"elapsed_seconds":2,"iterations":12}]}')
        self.assertEqual(signature(a), signature(b))
        b["a"][0]["iterations"] = 13
        self.assertNotEqual(signature(a), signature(b))
        with self.assertRaisesRegex(ValueError, "duplicate"):
            deterministic(b'{"name":"x","name":"y"}')

    def sample(self):
        def trial(stage, t):
            return {
                "stage": stage,
                "progress_to": t,
                "accepted": True,
                "relative_force_residual": 1e-12,
                "joint_path_error": {
                    "maximum_slip_error_m": 0.25,
                    "slip_budget_m": 0.25,
                    "maximum_dissipation_error_kpa_m": 0.25,
                    "dissipation_budget_kpa_m": 0.25,
                },
            }

        return {
            "complete": True,
            "case": {"settings": {"relative_force_tolerance": 1e-10}},
            "geostatic": {"attempts": [trial("geo", 1)]},
            "attempts": [
                trial("shear", 1),
                trial("open", 1),
                {
                    "stage": "recontact",
                    "accepted": False,
                    "progress_to": 0.8,
                    "committed_state_unchanged_on_rejection": True,
                },
                trial("recontact", 0.5),
                trial("recontact", 1),
                trial("reverse", 1),
                trial("reload", 1),
                trial("return", 1),
            ],
        }

    def test_checkpoint_does_not_count_rejected_trials(self):
        r = self.sample()
        self.assertEqual(checkpoint_count(r), 4)
        self.assertEqual(verify_trials(r)["recontact"], {"accepted": 2, "rejected": 1})
        del r["attempts"][3]
        with self.assertRaisesRegex(ValueError, "interior"):
            checkpoint_count(r)

    def test_bad_rollback_or_excess_error(self):
        r = self.sample()
        r["attempts"][2]["committed_state_unchanged_on_rejection"] = False
        with self.assertRaisesRegex(ValueError, "rollback"):
            verify_trials(r)
        for key in ("maximum_slip_error_m", "maximum_dissipation_error_kpa_m"):
            r = self.sample()
            r["attempts"][3]["joint_path_error"][key] = 0.251
            with self.assertRaisesRegex(ValueError, "tolerance"):
                verify_trials(r)
