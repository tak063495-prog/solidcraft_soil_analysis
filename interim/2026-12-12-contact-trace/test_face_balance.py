import math
import unittest
from fractions import Fraction
from types import SimpleNamespace

import numpy as np
from face_balance import DEPTHS, HASHES, HERE, OUT, WINDOWS, digest, load, summarize
from face_elastic import (
    NEAR,
    PIN,
    STRAIN,
    E,
    distance,
    grid,
    strain_error,
    stress_limit,
)
from face_elastic import OUT as BULK
from face_equilibrium import (
    INVERSE,
    LIMIT,
    UNIT,
    certify_inverse,
    integers,
    interface,
    product,
    residuals,
    robust,
)
from normal_rational import normal


class ExactBranch(unittest.TestCase):
    def test_paired_mass(self):
        first = np.arange(25)
        second = first + 25
        ix = np.stack([first[:15], first[10:]])
        dofs, a, q = interface(first, second, ix)
        np.testing.assert_array_equal(dofs, np.arange(150))
        np.testing.assert_array_equal(a, a.T)
        np.testing.assert_array_equal(a.sum(axis=1), 0)
        z = -np.linspace(1, 2, 25)
        v = np.zeros((50, 3))
        v[:25, :2] = [1, -2]
        v[:25, 2] = z
        w, d = integers(v.ravel())
        f = (a @ w).reshape(2, 25, 3)
        np.testing.assert_array_equal(f[0], -f[1])
        self.assertEqual(
            list(f[0, :, :2].sum(axis=0)), [200000 * q * d, -400000 * q * d]
        )
        kind, _, (ref, unit) = normal(z, np.zeros_like(z), ix)
        self.assertEqual(kind, "compression")
        np.testing.assert_array_equal(f[0, :, 2] * unit, -ref * q * d)

    def test_inverse_and_large_signed_values(self):
        a = np.array([[500, 0], [-250, 500]], object)
        self.assertEqual(certify_inverse(a, 1), INVERSE)
        with self.assertRaisesRegex(ValueError, "uncertified"):
            certify_inverse(a, 10)
        with self.assertRaisesRegex(ValueError, "singular"):
            certify_inverse(np.zeros((2, 2), object), 1)
        b = np.array([[2**160, -(2**119)], [2**140, 0]], object)
        np.testing.assert_array_equal(product(a, b), a @ b)
        with self.assertRaises(ValueError):
            integers(np.array([np.inf]))

    def test_rational_free_residual_includes_prescribed_column(self):
        g = SimpleNamespace(
            constraint=np.array([np.nan, 0.0]),
            initial=np.array([2.0, 4.0]),
            load=np.array([6.0, 4.0]),
        )
        op = (np.array([[3, 6]], object), 2)
        values = np.array([[1.0, -0.5], [2.0, 0.5]])
        clock = np.array([[0.0, 0.25, 0.0], [1.0, 0.25, 0.0]])
        # r=-1 and r=1/2, with load norms 5 and sqrt(52).
        self.assertEqual(
            list(residuals(g, op, values, clock)),
            [(Fraction(1, 25), UNIT // 200), (Fraction(1, 208), UNIT // 400)],
        )

    def test_uncertain_cone_and_touch(self):
        field = np.zeros((2, 3, 15), dtype=object)
        field[:, 0] = 3
        field[:, 2] = 2
        self.assertTrue(robust(field, 1, 0, True))
        self.assertFalse(robust(field, 1, 1, True))
        field[:, 2] = 3
        self.assertTrue(robust(field, 1, 1, True))
        self.assertFalse(robust(field, 1, 0, False))
        field[:, 2] = 0
        self.assertFalse(robust(field, 1, 1, False))
        field[:, 2] = -1
        self.assertTrue(robust(field, 1, 1, False))
        self.assertFalse(robust(field, 1, UNIT, False))

    def test_strict_limit_not_float_comparison(self):
        rows = [
            (i, LIMIT**2 + d * Fraction(1, 10**60), 1, True, None)
            for i, d in enumerate((-1, 0, 1), 1)
        ]
        a = summarize(rows)
        self.assertEqual((a["below"], a["peak_step"]), (1, 3))
        self.assertEqual(math.sqrt(rows[0][1]), math.sqrt(rows[-1][1]))
        with self.assertRaises(ValueError):
            summarize(rows[::2])

    def test_elastic_envelope(self):
        self.assertLess(strain_error(), STRAIN)
        with self.assertRaises(ValueError):
            grid(np.array([0.1]))
        with self.assertRaises(ValueError):
            distance(np.zeros(3), np.array([1, 2, NEAR + 1]))
        with self.assertRaises(ValueError):
            stress_limit([0, 0, 400 * E, 0, 200 * E, 200 * E])
        self.assertEqual(
            stress_limit([0, 0, 0, 0, 0, 1])["principal_abs_upper_kpa"], 79
        )

    def test_archives(self):
        self.assertEqual(digest(OUT), PIN)
        result = load(OUT)
        bulk = load(BULK)
        self.assertEqual(bulk["balance"], PIN)
        self.assertEqual(tuple(result["cases"]), tuple(map(str, DEPTHS)))
        for side in HASHES:
            self.assertEqual(bulk["sides"][side]["principal_abs_upper_kpa"], 733)
            self.assertLessEqual(
                max(bulk["sides"][side]["max_grid_difference"].values()), NEAR
            )
            for depth, cases in result["cases"].items():
                item = cases[side]
                saved = load(HERE / "contact-travel" / "stick-prefix.json")[side][depth]
                self.assertEqual(item["record"], saved["record"])
                if depth != "p8":
                    self.assertEqual(
                        item["trace_sha256"], result["cases"]["6"][side]["trace_sha256"]
                    )
                for k, (a, b) in WINDOWS.items():
                    r = item["windows"][k]
                    self.assertEqual(
                        (r["first"], r["last"], r["tested"]), (a, b, b - a + 1)
                    )
                    for metric in ("tested", "below", "enclosed"):
                        self.assertEqual(
                            r[metric], sum(q[metric] for q in r["stages"].values())
                        )
                    p8 = depth == "p8" and k == "stick"
                    self.assertEqual(
                        r["below"], (8 if side == "plus" else 9) if p8 else b - a + 1
                    )
                    self.assertEqual(r["enclosed"], 828 if p8 else b - a + 1)
                    self.assertEqual(Fraction(*r["peak_squared"]) < LIMIT**2, not p8)
                    if depth != "p8":
                        self.assertLess(r["max_delta_to_replay"], 1e-13)
                        self.assertLess(r["largest_linear_radius_1e-18_m"], 10**6)
