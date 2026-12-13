import unittest

import numpy as np
from rule_matrix import PATH, assess, gate, load, q, report


class RuleMatrixTests(unittest.TestCase):
    def test_finite_matrix(self):
        data = report()
        self.assertEqual(data, load(PATH))
        self.assertFalse(data["continuous_equilibrium_verified"])
        self.assertEqual(len(data["references"]), 12)
        self.assertEqual(len(set(data["principal"].values())), 12)
        levels = data["levels"]
        self.assertEqual(len(levels), 21)
        self.assertEqual(
            [(r["order"], r["rule"]) for r in levels if not r["all_within"]],
            [(10, "duffy"), (12, "duffy")],
        )
        q10 = levels[0]
        self.assertTrue(np.all(np.array(q10["values"][6:]) <= q.LIMIT))
        self.assertFalse(q10["all_within"])
        self.assertGreater(levels[8]["max"][1], q.LIMIT)
        self.assertLess(
            max(max(pair) for pair in data["p8_against_deeper"].values()), 0.000104
        )

    def test_each_metric_has_its_own_maximum(self):
        m = [[0.0, 0.0] for _ in range(12)]
        m[0][0] = m[-1][1] = q.LIMIT
        self.assertEqual(gate(m)["worst"], [0, 11])
        self.assertTrue(gate(m)["all_within"])
        m[4][0] = np.nextafter(q.LIMIT, np.inf)
        self.assertFalse(gate(m)["all_within"])
        for invalid in (
            m[:-1],
            m + [[0, 0]],
            m[:-1] + [[0, float("nan")]],
            m[:-1] + [[-1, 0]],
        ):
            with self.assertRaises(ValueError):
                gate(invalid)

    def test_disjoint_quantities(self):
        _, _, refs = q.references()
        p = refs["plus"]
        for idx, key in enumerate(("slip", "signed_area_integral")):
            actual = assess(p | {key: p[key] * 1.5}, p)
            self.assertAlmostEqual(actual[idx], 0.5)
            self.assertEqual(actual[1 - idx], 0)
        with self.assertRaises(ValueError):
            assess(p | {"position": p["position"][::-1]}, p)
