"""Check switch, original parent, iteration budget and immutable archived evidence."""

import gzip
import json
import unittest

from compare import load
from experiment import HERE
from switch_audit import compare, verify_solve

EVIDENCE = HERE / "switch-evidence"


def events(mode):
    return [
        json.loads(line)
        for line in gzip.decompress(
            (EVIDENCE / (mode + ".jsonl.gz")).read_bytes()
        ).splitlines()
    ]


class DelayedILUT(unittest.TestCase):
    def test_both_stops(self):
        saved = load(EVIDENCE / "summary.json")
        binary = load(EVIDENCE / "build.json")["binary"]
        for mode, counts, total in (
            ("retained", (7, 10), 9471),
            ("previous", (3, 3), 2863),
        ):
            result = compare(mode, events(mode), binary)
            fields = saved[mode].pop("fields")
            self.assertEqual(saved[mode], result)
            self.assertEqual(result["verdict"], "ok")
            self.assertEqual((sum(result["switched"]), result["newton"]), counts)
            self.assertEqual(result["linear"], total)
            self.assertEqual(fields["last_return"]["mismatches"], 0)
            self.assertEqual(fields["points"], 129600)
            for key in (
                "equivalent_plastic_strain",
                "displacement_m",
                "effective_stress_compression_positive_kpa",
            ):
                self.assertLess(fields["fields"][key]["relative_norm"], 2e-14)

    def test_switch_boundary_and_shared_budget(self):
        solve = next(
            e["linear_solve"]
            for e in events("retained")
            if e["kind"] == "linear_solved"
        )
        self.assertFalse(
            verify_solve(
                solve | {"iterations": 900, "restarts": 2, "method": "csr_gmres_ilu0"}
            )
        )
        self.assertTrue(verify_solve(solve | {"iterations": 901, "restarts": 3}))
        self.assertTrue(verify_solve(solve | {"iterations": 3000, "restarts": 9}))
        for invalid in (
            {"iterations": 3001, "restarts": 10},
            {"method": "csr_gmres_ilut"},
            {"iterations": 900, "restarts": 2},
            {"restarts": 0},
            {"true_relative_residual": 1.01e-10},
            {"dimension": 5},
        ):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                verify_solve(solve | invalid)

    def test_parent_settings_and_final_record(self):
        for name in ("parent", "threshold", "force", "stale"):
            trace = events("retained")
            binary = trace[0]["binary"]
            if name == "parent":
                trace[0]["parent"] = "0" * 64
            elif name == "threshold":
                trace[0]["settings"]["linear_solver"]["options"][
                    "ilut_after_restarts"
                ] = 4
            elif name == "force":
                trace[-1]["force"] = 1e-6
            else:
                trace[-1]["state"] = trace[0]["parent"]
            with self.subTest(name=name), self.assertRaises(ValueError):
                compare("retained", trace, binary)
