"""Check the jump response norms, load-space enclosure and propagation."""

import unittest
from fractions import Fraction

import numpy as np
from chain_balance import ATTO, LIMIT, digest, geometry, integers, load, output, overlap
from chain_bounds import history_ratio
from direction_balance import DIRECTION, OUT, accumulate, attenuate, incoming
from jump_bounds import force_box, gain


class JumpBounds(unittest.TestCase):
    def test_spectral(self):
        # Sample integer perturbations with nonsymmetric matrices and both signs.
        rng = np.random.default_rng(835)
        for _ in range(50):
            a = rng.integers(-10000, 10001, (3, 2))
            e = rng.integers(0, 51, (3, 2))
            upper = gain(a.astype(object), e.astype(object))
            for j in range(64):
                b = a + e * (2 * ((j >> np.arange(6).reshape(3, 2)) & 1) - 1)
                norm = np.linalg.norm(b[:2], 2) + 1.5 * np.linalg.norm(b[2:])
                self.assertGreaterEqual(upper, norm)
        with self.assertRaises(ValueError):
            gain(a, -e)

    def test_contact_box(self):
        base = np.arange(25).astype(object)
        op = np.eye(25, dtype=int).astype(object)
        e, q, count = force_box(base, op, 2)
        self.assertEqual(q, 500000000)
        self.assertGreater(count, 1)
        np.testing.assert_array_equal(e, 2 * (base + 1))
        with self.assertRaises(ValueError):
            force_box(base, op, 1)
        with self.assertRaises(ValueError):
            force_box(base, -op, 2)

    def test_one_attenuation(self):
        total = np.full(25, 1000, object)
        prior = attenuate(total, 10**7)
        mock = {"outgoing": (prior + 7).tolist()}
        accumulate(mock, total, prior)
        self.assertEqual(mock["incoming"], [10] * 25)
        self.assertEqual(mock["outgoing"], [1007] * 25)
        with self.assertRaises(ValueError):
            incoming(total, {"rate_ppb": 10**7, "incoming": [7] * 25})

    def test_step_835(self):
        g = geometry()
        f, q = integers(g.load)
        scale = Fraction(f @ f, q * q)
        self.assertEqual(digest(OUT), DIRECTION)
        report = load(output(835))
        self.assertEqual(report["prior"], digest(output(834)))
        self.assertEqual(report["direction"], DIRECTION)
        for side, r in report["sides"].items():
            cert = load(OUT)["sides"][side]
            self.assertEqual(r["incoming"], cert["incoming"])
            self.assertEqual(r["after"]["history_upper"], cert["directional_upper"])
            self.assertEqual(len(r["correction"]), 600)
            self.assertLess(r["factor_ppb"], 10**9)
            self.assertLess(r["change_upper"] + r["corrected_error_upper"], 10**9)
            overlap(r["coarse"], r["after"])
            self.assertGreater(r["saved"]["lower"], ATTO * LIMIT)
            self.assertGreater(r["before"]["lower"], ATTO * LIMIT)
            self.assertLess(r["after"]["upper"], ATTO * LIMIT)
            carry = attenuate(np.array(r["outgoing"], object), cert["rate_ppb"])
            self.assertLessEqual(history_ratio(carry, scale), 4200228)

    def test_contact_enclosure_836(self):
        g = geometry()
        f, q = integers(g.load)
        scale = Fraction(f @ f, q * q)
        data = load(output(836))
        self.assertEqual(data["contraction_space"], "paired_loads")
        self.assertEqual(data["direction"], DIRECTION)
        self.assertEqual(data["prior"], digest(output(835)))
        for side, r in data["sides"].items():
            old = load(output(835))["sides"][side]
            rate = load(OUT)["sides"][side]["rate_ppb"]
            prior = attenuate(np.array(old["outgoing"], object), rate)
            self.assertEqual(r["incoming"], prior.tolist())
            self.assertEqual(r["after"]["history_upper"], history_ratio(prior, scale))
            self.assertGreater(r["saved"]["lower"], ATTO * LIMIT)
            self.assertGreater(r["before"]["lower"], ATTO * LIMIT)
            self.assertLess(r["after"]["upper"], ATTO * LIMIT)
            overlap(r["coarse"], r["after"])
            self.assertEqual(r["possible_cells"], 5174)
            self.assertLessEqual(r["factor_ppb"], 443175765)
            self.assertEqual(len(r["correction"]), 600)
            self.assertLess(r["corrected_error_upper"], r["initial_error_range"][0])
            self.assertLess(r["corrected_error_upper"] + r["change_upper"], 10**9)
            self.assertTrue(
                all(a >= b for a, b in zip(r["outgoing"], old["outgoing"], strict=True))
            )
            next_force = attenuate(np.array(r["outgoing"], object), rate)
            self.assertLessEqual(history_ratio(next_force, scale), 5641434)
