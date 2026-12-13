import unittest
from fractions import Fraction

import numpy as np
from boundary_reaction import GRID, compare_levels, decompose, dyadic


class MarginIdentityTests(unittest.TestCase):
    def test_polarization_is_exact_even_when_middle_alone_changes(self):
        before = [[2], [4], [5]]
        after = [[2], [5], [5]]
        a, b, parts = decompose(np.array([before, after], dtype=object))
        self.assertEqual((a, b, parts), (3, 9, [0, 6, 0]))

    def test_noninteger_levels_and_denominator(self):
        old = [[0.1, 2.0], [0.3, 0.0], [0.7, 0.02]]
        new = [[0.1, 2.1], [0.1, 0.4], [0.2, -0.23]]

        def margin(values):
            x, y, z = [[Fraction(v) for v in level] for level in values]
            return sum(
                (a - b) ** 2 - (b - c) ** 2 for a, b, c in zip(x, y, z, strict=True)
            )

        z, d = dyadic(np.array([old, new]))
        a, b, p = decompose(z)
        self.assertEqual(Fraction(a, d * d), margin(old))
        self.assertEqual(Fraction(b, d * d), margin(new))
        self.assertEqual(Fraction(sum(p), d * d), margin(new) - margin(old))
        self.assertEqual(decompose(z[::-1]), (b, a, [-v for v in p]))
        with self.assertRaisesRegex(ValueError, "finite"):
            dyadic(np.array([np.nan]))

    def test_full_stage_excludes_parent_but_checks_it(self):
        a = np.zeros((3, GRID + 1, 54, 3))
        a[0, 0] = 5
        b = a.copy()
        b[0, 1] = 2
        b[2, GRID, 2, 2] = 3
        split = {"first": 1, "full": 3}
        report = compare_levels(a, b, split)
        rows = report["integer_numerators"]
        self.assertEqual(rows["open"]["after"], "0")
        self.assertEqual(rows["closing"]["after"], str(54 * 3 * 4))
        self.assertEqual(rows["closed"]["after"], "-9")
        self.assertEqual(rows["all"]["after"], str(54 * 3 * 4 - 9))
        self.assertEqual(
            report["first_changed_reaction_sample"],
            {"256": 1, "512": None, "1024": GRID},
        )
        b[1, 0] = 1
        with self.assertRaisesRegex(ValueError, "opening"):
            compare_levels(a, b, split)
