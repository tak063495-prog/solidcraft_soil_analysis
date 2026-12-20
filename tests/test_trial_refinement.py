"""Check the trial's local midpoint, solve and contribution tables."""

import copy
import unittest

from scripts import trial_refinement as ref
from scripts import trial_validation as v


class Refinement(unittest.TestCase):
    def test_all_knots_and_stops(self):
        data = v.evidence("local.json")
        original = v.evidence("paths.json")
        ref.local(data, original, v.history)
        for path in ("A69", "B69", "halfRedo", "lastA"):
            broken = copy.deepcopy(data)
            broken["paths"][path]["history"][-1][0] = 0.999
            with self.assertRaises(ValueError):
                ref.local(broken, original, v.history)
        data["changes"]["A69"]["span"][1] += 1e-10
        with self.assertRaises(ValueError):
            ref.local(data, original, v.history)

    def test_attribution(self):
        src = v.evidence("spatial.json")["p8"]["source"]
        data = v.evidence("sources.json")
        rows = ref.sources(data, src)
        self.assertEqual(rows[34]["step"], 864)
        self.assertAlmostEqual(rows[34]["direct"], 0.9999738261)
        data["rows"][25]["weights"][4] += 1e-5
        with self.assertRaises(ValueError):
            ref.sources(data, src)

    def test_recomputed_bounds(self):
        data = v.evidence("adaptive.json")
        head = v.FILES["fixed-876.json"]
        slip = v.evidence("slip.json")
        result = ref.adaptive(data, head, slip)
        self.assertEqual(len(result), 4)
        for method in result.values():
            self.assertLess(method["used"] / method["full"], 0.30)
            self.assertEqual(len(method["rows"]), 47)
        for k in ("squares", "signed_squares", "field", "signed"):
            broken = copy.deepcopy(data)
            row = broken["5"]["minus"]["steps"][34]
            if k.endswith("squares"):
                row[k][2] = 0
            else:
                row[k]["upper_ppb"] -= 1
            with self.assertRaises(ValueError):
                ref.adaptive(broken, head, slip)
        data["4"]["plus"]["stats"][10][3] += 1
        with self.assertRaises(ValueError):
            ref.adaptive(data, head, slip)
