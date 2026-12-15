"""Check recovered parents and the finite differences without a solver binary."""

import copy
import json
import unittest

from terminal_tangents import (
    ARCHIVE,
    DIRECTIONS,
    EXPECTED,
    FACTORS,
    OUT,
    PROBE,
    STEPS,
    assess,
    endpoints,
    local_inputs,
    sha,
)


class TerminalTangents(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads(OUT.read_bytes())

    def test_fixed_requests_and_stress_estimates(self):
        data = self.data
        self.assertEqual(data["global_trials_added"], 0)
        self.assertEqual(data["selection_sha256"], EXPECTED)
        self.assertEqual(sha(ARCHIVE), EXPECTED)
        self.assertEqual(data["primal_sha256"], PROBE)
        self.assertEqual(data["calls"], 484)
        self.assertEqual(
            set(data["checks"]),
            {"centers"} | {f"{k}-{h}" for k in DIRECTIONS for h in STEPS},
        )
        source = local_inputs()
        self.assertEqual(len(data["cases"]), 4)
        for index, case in enumerate(data["cases"]):
            p = source[index % 2]
            q = p["request"]
            factor = FACTORS[index // 2]
            self.assertEqual(case["id"], f"{q['id']}/fixed-{factor}")
            self.assertEqual((case["factor"], case["plastic"]), (factor, factor))
            scores = assess(q, case["tangent"], case["measurements"])
            self.assertEqual(scores, case["errors"])
            for group in scores.values():
                for name, row in group.items():
                    self.assertTrue(row["evaluated"])
                    self.assertEqual(
                        row["passed"],
                        name in ("fourth", "2e-08", "2e-09")
                        or (name == "2e-10" and index != 2),
                    )
                    if name == "fourth":
                        self.assertLess(row["component"], 1.059e-9)
                        self.assertLess(row["frobenius"], 7.53e-11)

    def test_missing_perturbation_invalidates_only_dependent_differences(self):
        case = dict(self.data["cases"][0], point=351)
        obs = copy.deepcopy(case["measurements"])
        obs["mixed"]["1e-07"] = {"problems": {"q": "changed plastic count"}}
        result = assess(case, case["tangent"], obs)
        self.assertEqual(result["axis"], case["errors"]["axis"])
        for k in ("1e-07", "fourth"):
            self.assertEqual(result["mixed"][k], {"passed": False, "evaluated": False})
        self.assertTrue(result["mixed"]["2e-08"]["passed"])
        del obs["mixed"]["2e-10"]
        with self.assertRaisesRegex(ValueError, "wrong widths"):
            assess(case, case["tangent"], obs)

    def test_no_derivative_on_solver_failure(self):
        rows = [{"error": "local stop"}] * 12
        samples = [{"id": str(i)} for i in range(12)]
        self.assertEqual(len(endpoints(samples, rows, {})["problems"]), 12)
        with self.assertRaisesRegex(ValueError, "incomplete"):
            endpoints(samples, rows[:-1], {})

    def test_incorrect_column_and_nonfinite_stress(self):
        case = dict(copy.deepcopy(self.data["cases"][1]), point=351)
        case["tangent"][1] += 1
        result = assess(case, case["tangent"], case["measurements"])
        self.assertTrue(all(not d["fourth"]["passed"] for d in result.values()))
        case["measurements"]["axis"]["2e-08"]["stress"][0][0] = float("nan")
        with self.assertRaisesRegex(ValueError, "stress"):
            assess(case, case["tangent"], case["measurements"])
