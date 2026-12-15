"""Check step 830 contraction certificates and the independent refined replay."""

import copy
import unittest
from fractions import Fraction

import numpy as np
from slip_balance import ATTO, ONSET, OUT, REFINED, START, compare, digest, load, move
from slip_contraction import BOX, ROUND, cover, enclosure, step_bound


class Contraction(unittest.TestCase):
    def test_known_linear_map_with_force_error(self):
        matrix = np.array([[500, 0], [0, 400]], dtype=object)
        x = np.array([[[ROUND // 4, ROUND // 4]], [[0, 0]]], dtype=object)
        residual = np.array([1, 0], dtype=object), 4, Fraction(1, 100), 1
        guess, eta = step_bound((matrix, 1, matrix.astype(float)), x, residual)
        self.assertEqual(list(guess), [0.0005, 0.0])
        self.assertGreaterEqual(eta, Fraction(1, 2000) + Fraction(1, 400))
        self.assertLess(eta, Fraction(31, 10000))

    def test_invariant_box_required(self):
        self.assertEqual(enclosure(BOX / 2, 500000), BOX)
        with self.assertRaisesRegex(ValueError, "invariant"):
            enclosure(BOX / 2, 500001)
        for rate in (1000000, -1):
            with self.assertRaises(ValueError):
                enclosure(BOX / 5, rate)

    def test_cell_bounds(self):
        ix = np.stack([np.arange(15), np.arange(10, 25)])
        p = np.zeros((2, 3, 15), dtype=object)
        p[:, 2] = 2
        w, _, count, witness = cover(p, 1, ix, BOX, 2)
        self.assertEqual((sum(w), count, witness), (0, 0, False))
        p[:, 0] = 3
        _, _, count, witness = cover(p, 1, ix, BOX, 2)
        self.assertEqual((count, witness), (32, False))
        p[:, 0] = 4
        w, d, count, witness = cover(p, 1, ix, BOX, 2)
        self.assertEqual((count, witness), (32, True))
        self.assertGreaterEqual(sum(w), d)
        p[:, 2] = 0
        with self.assertRaisesRegex(ValueError, "compression"):
            cover(p, 1, ix, BOX, 2)

    def test_only_free_components_move(self):
        v = np.zeros(750)
        free = np.arange(750) % 5 != 0
        target, change = move(v, free, [-10000] * 600)
        self.assertTrue((target[~free] == 0).all())
        self.assertTrue((v == 0).all())
        self.assertEqual(change, Fraction(1e-14))
        with self.assertRaises(ValueError):
            move(v, free, [1] * 599)
        with self.assertRaises(ValueError):
            move(v, free, [int(BOX * ATTO) + 1] * 600)

    def test_enclosures_and_archives(self):
        self.assertEqual(digest(ONSET), START)
        baseline, refined = load(OUT), load(REFINED)
        compare(baseline, refined)
        for side in ("plus", "minus"):
            saved = load(ONSET)["cases"][side]["6"]["rows"][-1]
            for data in (baseline, refined):
                result = data["sides"][side]
                self.assertEqual(result["before"], saved)
                self.assertEqual(result["before"]["status"], "exceeds")
                self.assertEqual(result["after"]["status"], "below")
                self.assertLess(result["after"]["upper"], 10**8)
                self.assertEqual(
                    result["cover"],
                    {"depth": 8, "factor_ppm": 96928, "possible_cells": 290},
                )
                self.assertEqual(len(result["correction"]), 600)
                self.assertLessEqual(
                    max(map(abs, result["correction"])), result["change_upper"] + 1
                )
            row = refined["sides"][side]
            self.assertEqual(row["initial_error_range"], [70087, 624776])
            self.assertEqual(row["corrected_error_upper"], 277344)
            self.assertLess(row["after"]["upper"], 30 * 10**6)

    def test_reject_incompatible_refinement(self):
        a, b = load(OUT), load(REFINED)
        for change in (
            lambda r: r["correction"].__setitem__(1, 0),
            lambda r: r["after"].update(lower=10**10, upper=10**11),
            lambda r: r.update(initial_error_range=[10**8, 10**9]),
        ):
            c = copy.deepcopy(b)
            change(c["sides"]["plus"])
            with self.assertRaises(ValueError):
                compare(a, c)
