"""Independent exact controls for the fixed-point cut triangle integral."""

import math
import random
import subprocess
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

from normal_rational import POWERS, factorials
from pressure_partial import UNIT, arg, moments


def full(c):
    return [
        sum(
            Fraction(
                2
                * 24
                * 24
                * factorials([i + j for i, j in zip(p, q, strict=True)])
                * v,
                math.factorial(10) * factorials(p) * factorials(q),
            )
            for q, v in zip(POWERS, c, strict=True)
        )
        for p in POWERS
    ]


def clipped(axis, t):
    # Integrate on x=lambda_axis >= t. For each alpha the other two
    # coordinates can be integrated out by the beta integral.
    def weight(a):
        n = 5 - a
        return Fraction(48, math.factorial(a) * math.factorial(n)) * sum(
            (-1) ** j
            * math.comb(n, j)
            * (
                (1 - t ** (a + j + 2)) / (a + j + 2)
                - t * (1 - t ** (a + j + 1)) / (a + j + 1)
            )
            for j in range(n + 1)
        )

    return [UNIT * weight(p[axis]) for p in POWERS]


def gap(x, y):
    return sum(abs(a - b) for a, b in zip(x, y, strict=True))


class PartialMomentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = Path(tmp.name) / "moments.exe"
        subprocess.run(
            [
                "rustc",
                "--edition=2021",
                "-O",
                "-C",
                "overflow-checks=yes",
                Path(__file__).with_name("normal_partial.rs"),
                "-o",
                cls.exe,
            ],
            check=True,
        )

    def test_cuts_at_each_corner_and_complement(self):
        requests = []
        expected = []
        for axis in range(3):
            for t in (Fraction(1, 8), Fraction(3, 8), Fraction(7, 8)):
                c = [int(UNIT * (Fraction(p[axis], 4) - t)) for p in POWERS]
                plus = clipped(axis, t)
                minus = [a - b for a, b in zip(plus, full(c), strict=True)]
                for depth in (0, 1, 3):
                    requests.extend([(c, depth), ([-v for v in c], depth)])
                    expected.extend([plus, minus])
        for (_, r, m), target in zip(
            moments(self.exe, requests), expected, strict=True
        ):
            self.assertLessEqual(gap(m, target), r)

    def test_nondyadic_linear_cut(self):
        # Zero line at x=1/7 uses a rounded intercept at every depth.
        c = [(7 * p[2] - 4) * UNIT // 32 for p in POWERS]
        result = moments(self.exe, [(c, d) for d in (0, 2, 6)])
        exact = [Fraction(7, 8) * x for x in clipped(2, Fraction(1, 7))]
        for _, r, m in result:
            self.assertLessEqual(gap(m, exact), r)

    def test_reversal_identity_for_general_quartics(self):
        rng = random.Random(4068)
        for _ in range(6):
            c = [rng.randrange(-UNIT, UNIT) for _ in POWERS]
            target = full(c)
            pairs = moments(self.exe, [(c, 7), ([-v for v in c], 7), (c, 10)])
            (_, r, m), (_, s, n), (_, fine, q) = pairs
            self.assertLessEqual(
                gap([x - y for x, y in zip(m, n, strict=True)], target), r + s
            )
            self.assertLessEqual(gap(m, q), r + fine)
            self.assertLess(fine, r)

    def test_constant_mass_and_flat_plane(self):
        for z in (UNIT, 0, -UNIT):
            _, r, m = moments(self.exe, [([z] * 15, 1)])[0]
            self.assertLessEqual(gap(m, full([max(z, 0)] * 15)), r)
        # Interior negative coefficients can coexist with three zero vertices.
        c = [0 if 4 in p else (-UNIT if p[0] else UNIT) for p in POWERS]
        (_, r, m), (_, s, n) = moments(self.exe, [(c, 0), (c, 8)])
        self.assertLessEqual(gap(m, n), r + s)

    def test_invalid(self):
        for c, d in (([0] * 15, 16), ([0] * 14, 0), ([UNIT + 1] * 15, 0)):
            with self.assertRaises(ValueError):
                arg(c, d)
