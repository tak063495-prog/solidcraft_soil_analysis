"""The single-increment diagnostic must reproduce the original rejection before comparison."""

import gzip
import json
import unittest

from compare import load
from experiment import HERE
from stall import MODES
from stall_audit import RETAINED, compare


class StallTest(unittest.TestCase):
    def setUp(self):
        d = HERE / "stall-evidence"
        self.summary = load(d / "summary.json")
        self.logs = {
            m: [
                json.loads(row)
                for row in gzip.decompress(
                    (d / (m + ".jsonl.gz")).read_bytes()
                ).splitlines()
            ]
            for m in MODES
        }
        self.binary = load(d / "build.json")["binary"]
        self.last = self.logs["original"][1:-1]
        self.settings = self.logs["original"][0]["settings"]

    def replay(self):
        return compare(self.logs, self.binary, self.settings, self.last)

    def test_results(self):
        reports = self.replay()
        self.assertEqual(reports, self.summary["reports"])
        self.assertEqual(
            [reports[k]["linear"] for k in MODES], [3000, 5542, 4818, 3620]
        )
        self.assertEqual(
            [reports[k]["verdict"] for k in MODES], ["gmres", "ok", "ok", "ok"]
        )
        self.assertEqual(set(self.summary["fields"]), {"rcm_cm", "rcm_long", "cm_long"})
        for pair in self.summary["fields"].values():
            self.assertEqual(pair["last_return"]["mismatches"], 0)
            for field in (
                "effective_stress_compression_positive_kpa",
                "displacement_m",
                "equivalent_plastic_strain",
            ):
                self.assertLess(pair["fields"][field]["relative_norm"], 3e-14)

    def test_replay_and_rollback(self):
        self.logs["original"][-1]["state"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "rollback"):
            self.replay()
        with self.assertRaisesRegex(ValueError, "not reproduced"):
            compare(self.logs, self.binary, self.settings, self.last[:-1])

    def test_same_input_and_controls(self):
        self.logs["cm"][2]["relative_force_residual"] = 1e-10
        with self.assertRaisesRegex(ValueError, "first linearization"):
            self.replay()
        self.logs["rcm"][0]["settings"]["relative_linear_tolerance"] = 1e-8
        with self.assertRaisesRegex(ValueError, "settings"):
            self.replay()

    def test_wrong_terminal_force(self):
        self.logs["long"][-1]["force"] = 0
        with self.assertRaisesRegex(ValueError, "outcome"):
            self.replay()


class RetainedTest(unittest.TestCase):
    def setUp(self):
        folder = HERE / "retained-stall-evidence"
        self.logs = {
            key: [
                json.loads(row)
                for row in gzip.decompress(
                    (folder / (key + ".jsonl.gz")).read_bytes()
                ).splitlines()
            ]
            for key in RETAINED.modes
        }
        self.binary = load(folder / "build.json")["binary"]
        self.result = load(folder / "summary.json")

    def replay(self):
        source, *body, _ = self.logs["original"]
        return compare(self.logs, self.binary, source["settings"], body, trial=RETAINED)

    def test_retained_results_and_equal_load(self):
        reports = self.replay()
        self.assertEqual(reports, self.result["reports"])
        self.assertEqual(
            [r["linear"] for r in reports.values()], [3000, 3000, 6102, 1196]
        )
        self.assertEqual(
            [r["verdict"] for r in reports.values()], ["gmres", "gmres", "ok", "ok"]
        )
        fields = self.result["fields"]["maximum_ilut"]
        self.assertEqual(fields["last_return"]["mismatches"], 0)
        self.assertEqual(fields["points"], 129600)
        for k in (
            "displacement_m",
            "effective_stress_compression_positive_kpa",
            "equivalent_plastic_strain",
        ):
            self.assertLess(fields["fields"][k]["relative_norm"], 1e-14)

    def test_ilut_requires_original_limits_and_explicit_preconditioner(self):
        event = next(r for r in self.logs["ilut"] if r["kind"] == "linear_solved")
        event["linear_solve"]["method"] = "csr_gmres_ilu0"
        with self.assertRaisesRegex(ValueError, "linear solve"):
            self.replay()
        event["linear_solve"]["method"] = "csr_gmres_ilut"
        self.logs["ilut"][0]["settings"]["linear_solver"]["options"]["ilut"][
            "fill_limit"
        ] = 300
        with self.assertRaisesRegex(ValueError, "settings"):
            self.replay()

    def test_no_stale_rollback_or_wrong_long_basis(self):
        self.logs["long"][-1]["state"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "rollback"):
            self.replay()
        self.logs["long"][-1]["state"] = RETAINED.parent
        self.logs["maximum"][0]["settings"]["linear_solver"]["options"]["restart"] = 300
        with self.assertRaisesRegex(ValueError, "settings"):
            self.replay()
