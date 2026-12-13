import json
import unittest

from batch import HERE, sha
from dominant_points import FACTORS, POINTS, TRIALS, observations, verify_batch
from tight_check import MIDPOINT, ORIGINAL


class LocalStopping(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base = json.loads((HERE / "dominant.json").read_bytes())
        cls.tight = json.loads((HERE / "tight.json").read_bytes())

    def test_normalized_inputs_and_counts(self):
        self.assertEqual(sha(HERE / "dominant.json"), ORIGINAL)
        self.assertEqual(self.tight["standard_report"], ORIGINAL)
        self.assertEqual(self.tight["tight_source"], MIDPOINT)
        self.assertEqual(self.base["inputs"], self.tight["inputs"])
        self.assertEqual(self.base["archived_matches"], 40)
        self.assertEqual(self.tight["stopping_norm"], 1e-14)
        for group, n, limit in [(self.base, 20884, 1e-12), (self.tight, 24916, 1e-14)]:
            self.assertEqual(group["calls"], 72)
            self.assertEqual(group["groups"], {"251_success": 36, "297_success": 36})
            self.assertEqual(
                group["directions"], {"native_agree": n, "refined_agree": n}
            )
            self.assertEqual(
                set(group["points"]), {f"{t}/{p}" for t in TRIALS for p in POINTS}
            )
            count = 0
            for entry in group["points"].values():
                self.assertEqual(list(map(int, entry["levels"])), list(FACTORS))
                for factor, row in entry["levels"].items():
                    self.assertEqual(row["plastic_substeps"], int(factor))
                    self.assertEqual(sum(row["corrections"].values()), int(factor))
                    self.assertLess(row["max_terminal_norm"], limit)
                    count += sum(int(k) * v for k, v in row["corrections"].items())
            self.assertEqual(count, n)

    def test_one_fewer_correction_at_the_force_peak(self):
        for trial in TRIALS:
            key = f"{trial}/297"
            standard = self.base["points"][key]["levels"]
            strict = self.tight["points"][key]["levels"]
            for factor in FACTORS:
                old = standard[str(factor)]
                new = strict[str(factor)]
                if factor <= 192:
                    self.assertGreater(old["norm_after_first"][0], 1e-12)
                    self.assertTrue(new["vs_original"]["identical"])
                    self.assertEqual(old["corrections"], {"2": factor})
                else:
                    self.assertLess(old["norm_after_first"][1], 1e-12)
                    self.assertFalse(new["vs_original"]["identical"])
                    self.assertEqual(old["corrections"], {"1": factor})
                    self.assertGreater(old["vs_128"]["stress_kpa"], 7e-9)
                    self.assertLess(new["vs_128"]["stress_kpa"], 6e-12)
                self.assertEqual(new["corrections"], {"2": factor})
            self.assertLess(strict["256"]["vs_128"]["stress_kpa"], 2.4e-12)

    def test_tangent_peak_only_changes_at_sixteen(self):
        for trial in TRIALS:
            cases = self.tight["points"][f"{trial}/251"]["levels"]
            changed = [
                int(factor)
                for factor, row in cases.items()
                if not row["vs_original"]["identical"]
            ]
            self.assertEqual(changed, [16])
            self.assertEqual(cases["16"]["corrections"], {"3": 16})

    def test_cannot_relax_convergence_or_substitute_an_answer(self):
        for tol in (0, 1.01e-12, float("nan")):
            with self.assertRaisesRegex(ValueError, "strict"):
                verify_batch(iter(()), [], 1, "none", tolerance=tol)
        with self.assertRaisesRegex(ValueError, "terminal response"):
            list(
                observations(
                    [{"event": "begin"}, {"event": "end"}],
                    [{"event": "end", "index": 0}],
                    [],
                )
            )
