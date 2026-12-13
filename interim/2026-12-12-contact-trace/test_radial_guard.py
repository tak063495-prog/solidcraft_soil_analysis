import json
import math
import unittest
from fractions import Fraction as F

import numpy as np
from radial_guard import (
    CASES,
    HERE,
    ceil_sqrt,
    compute,
    dyadic,
    projected_squared,
    tighter,
)


class RadialProjectionTests(unittest.TestCase):
    def test_rational_square_and_root_rounding(self):
        rng = np.random.default_rng(857)
        for m, n in [(1, 1), (3, 4), (7, 6)]:
            A = rng.standard_normal((m, n))
            v = rng.standard_normal(m)
            exact = sum(
                sum(F(x) * F(y) for x, y in zip(col, v, strict=True)) ** 2
                for col in A.T
            ) / sum(F(z) ** 2 for z in v)
            value = projected_squared([dyadic(col) for col in A.T], v)
            self.assertEqual(value, exact)
            ceiling = ceil_sqrt(value)
            self.assertGreaterEqual(ceiling**2, value)
            self.assertLess((ceiling - F(1, 1 << 80)) ** 2, value)
        self.assertEqual(ceil_sqrt(F(81, 16)), F(9, 4))
        self.assertEqual(ceil_sqrt(F(0)), 0)
        self.assertEqual(ceil_sqrt(F(1, 1 << 300)), F(1, 1 << 80))

    def test_zero_and_inconsistent_shapes_rejected(self):
        with self.assertRaises(ValueError):
            projected_squared([dyadic([1.0, 2.0])], [0.0, 0.0])
        with self.assertRaises(ValueError):
            projected_squared([dyadic([1.0, 2.0])], [1.0])
        with self.assertRaises(ValueError):
            ceil_sqrt(-1)

    def test_original_history_and_force_signs(self):
        # A non-symmetric map catches accidental use of A instead of A.T.
        A = np.array([[0.0, 1.0], [8.0, 2.0]])
        v = np.array([3.0, 0.0])
        frob = np.linalg.norm(A)
        eps = float(frob * 0.1 + 0.02)
        row = {
            "step": 10,
            "lower_nm": 0.0,
            "upper_nm": 5e9,
            "signed_center_m": 3.0,
            "force_guard_kn": 0.1,
            "force_displacement_m": float(frob * 0.1),
            "remainder_m": eps,
            "support": 0.4,
            "history": 0.1,
        }
        cols = [dyadic(c) for c in A.T]
        bound = tighter(row, cols, v, frob)
        self.assertAlmostEqual(bound["projected_inverse_upper"], 1.0)
        self.assertLess(bound["lower_nm"] * 1e-9, 3.0 - 0.1 - 0.02 - 0.04)
        self.assertGreater(bound["lower_nm"] * 1e-9, 2.8399999)
        for angle in np.linspace(0, 2 * math.pi, 65):
            f = 0.1 * np.array([math.cos(angle), math.sin(angle)])
            self.assertLess(
                bound["lower_nm"] * 1e-9, np.linalg.norm(v + A @ f) - 0.02 - 0.04
            )
        with self.assertRaisesRegex(ValueError, "force allowance"):
            tighter(row | {"force_guard_kn": 0.2}, cols, v, frob)
        with self.assertRaisesRegex(ValueError, "signed center"):
            tighter(row, cols, v * 0.5, frob)

    def test_only_one_ambiguous_step_changes(self):
        recorded = json.loads((HERE / "radial-guard.json").read_bytes())
        changes = []
        for label in CASES:
            report = compute(label)
            self.assertEqual(report, recorded[label])
            self.assertFalse(report["passed"])
            self.assertIsNone(report["full_history_relative_upper"])
            self.assertEqual(report["consecutive"], 848 if label == "minus" else 851)
            for row in report["rows"]:
                self.assertGreaterEqual(row["lower_nm"], row["old_lower_nm"])
                self.assertLessEqual(row["directed_force_nm"], row["old_force_nm"])
                if row["before"] != row["after"]:
                    changes.append((label, row["step"], row["before"], row["after"]))
                    self.assertGreater(row["lower_nm"], 10.029)
        self.assertEqual(changes, [("plus-860", 857, "unresolved", "outside")])
