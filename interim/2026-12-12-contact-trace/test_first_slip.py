"""Independent constant and clipped affine checks of P4 slip moments."""

import math
import unittest
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from first_slip import (
    ATTO,
    BALANCE,
    HASHES,
    LIMIT,
    OUT,
    PIN,
    build,
    digest,
    interval,
    load,
    moments,
)
from normal_rational import POWERS


class FirstSlip(unittest.TestCase):
    def test_strict_threshold(self):
        self.assertEqual(interval(LIMIT**2, Fraction(0))["status"], "unresolved")
        self.assertEqual(interval((2 * LIMIT) ** 2, Fraction(0))["status"], "exceeds")
        self.assertEqual(interval(Fraction(0), (LIMIT / 2) ** 2)["status"], "below")
        with self.assertRaises(ValueError):
            interval(Fraction(-1), Fraction(0))

    def test_archive(self):
        data = load(OUT)
        self.assertEqual(data["balance"], digest(BALANCE))
        self.assertEqual(data["balance"], PIN)
        self.assertEqual(data["step"], 830)
        self.assertEqual(data["depths"], [8, 10, 12])
        for side in HASHES:
            cases = data["cases"][side]
            self.assertEqual(list(cases), ["p8", "4", "5", "6"])
            for key, case in cases.items():
                self.assertEqual(
                    case["record"], load(BALANCE)["cases"][key][side]["record"]
                )
                rows = case["rows"]
                self.assertEqual([v["depth"] for v in rows], [8, 10, 12])
                self.assertLessEqual(
                    max(v["lower"] for v in rows), min(v["upper"] for v in rows)
                )
                self.assertGreater(rows[-1]["lower"], LIMIT * ATTO)
                self.assertEqual(rows[-1]["status"], "exceeds")
            self.assertEqual(cases["6"]["rows"][1]["status"], "unresolved")
            self.assertLess(
                cases["6"]["rows"][-1]["upper"], cases["5"]["rows"][-1]["lower"]
            )

    def test_analytic_moments(self):
        with TemporaryDirectory() as folder:
            exe, code = build(Path(folder))
            self.assertEqual(code, load(OUT)["source"])
            c = np.zeros((2, 3, 15), object)
            h = 1 << 42
            c[0, 0] = -3 * h
            c[0, 1] = 4 * h
            c[0, 2] = 2 * h
            # t=(4+2 lambda,0) h, R=4.5h. Exactly integrate each
            # Bernstein test using the beta density of lambda.
            c[1, 0] = [4 * h + a * h // 2 for a, _, _ in POWERS]
            c[1, 2] = 3 * h
            for depth in (0, 3, 5):
                (_, e, m), (_, f, n) = moments(exe, c, depth)
                self.assertLessEqual(
                    sum(
                        abs(Fraction(x) - Fraction(sign * 2 * h, 75))
                        for row, sign in zip(m, (-3, 4), strict=True)
                        for x in row
                    ),
                    e,
                )
                errors = 0
                for (a, _, _), x, y in zip(POWERS, n[0], n[1], strict=True):

                    def integral(i):
                        return (1 - Fraction(1, 4) ** (i + 1)) / (i + 1)

                    # Marginal of the test, divided by area, is
                    # 2 * choose(4,a)/(5-a) * lambda^a (1-lambda)^(5-a).
                    exact = Fraction(2 * math.comb(4, a) * h, 5 - a) * sum(
                        (-1) ** j
                        * math.comb(5 - a, j)
                        * (2 * integral(a + j + 1) - integral(a + j) / 2)
                        for j in range(6 - a)
                    )
                    errors += abs(x - exact) + abs(y)
                self.assertLessEqual(errors, f)
            with self.assertRaises(ValueError):
                moments(exe, c, -1)
            c[0, 2, 0] = -1
            with self.assertRaises(ValueError):
                moments(exe, c, 3)
