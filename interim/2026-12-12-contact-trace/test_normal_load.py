"""Analytical virtual work and error bounds for assembled P8 normal loads."""

import unittest

import numpy as np
from normal_load import (
    ROOT,
    SHAPE_NORM,
    adaptive_load,
    assemble,
    distance,
    integrate_load,
)
from normal_opening import ALPHA, FACES, ROUND_M
from spatial import quadrature

XY = (ALPHA / 4) @ FACES
GRID, MAP = np.unique(XY.reshape(-1, 2), axis=0, return_inverse=True)
MAP = MAP.reshape(2, 15)


def coefficients(v):
    return v @ ROOT.T


class NormalLoadTests(unittest.TestCase):
    def test_closed_faces_recover_all_quartic_virtual_works(self):
        p = 1.0 + np.random.default_rng(0).random((2, 15))
        local, mass = integrate_load(p)
        weights, _, bern = quadrature(6)
        exact = ((p @ bern.T) * weights) @ (bern @ ROOT) / 2
        np.testing.assert_allclose(local, exact, atol=5e-15, rtol=0)
        self.assertTrue(np.any(local < 0))
        self.assertAlmostEqual(assemble(local, MAP).sum(), p.mean())
        self.assertEqual(mass, ROUND_M)

    def test_straight_cut_integrates_all_degree_four_monomials(self):
        for axis in range(2):
            x, y = GRID[:, [axis, 1 - axis]].T
            for a in (0.125, 0.5, 0.9375):
                p = coefficients(XY[..., axis] - a)
                local, mass = integrate_load(p, 0)
                force = assemble(local, MAP)
                for i in range(5):
                    for j in range(5 - i):
                        work = (
                            (1 - a ** (i + 2)) / (i + 2)
                            - a * (1 - a ** (i + 1)) / (i + 1)
                        ) / (j + 1)
                        actual = force @ (x**i * y**j)
                        self.assertAlmostEqual(
                            actual, work, delta=mass * SHAPE_NORM + 1e-15
                        )
                self.assertLess(mass, ROUND_M * 4)

    def test_small_circular_contact_near_center(self):
        r2 = 0.011**2
        p = coefficients(r2 - ((XY - 0.5) ** 2).sum(axis=-1))
        load, eps, depth, bound = adaptive_load(p, MAP)
        self.assertGreater(depth, 0)
        self.assertLessEqual(bound, 1e-3)
        total = np.pi * r2 * r2 / 2
        self.assertAlmostEqual(load.sum(), total, delta=eps / SHAPE_NORM)
        np.testing.assert_allclose(
            load @ GRID, [total / 2] * 2, rtol=0, atol=eps / SHAPE_NORM
        )
        # Rigid translation and both moments cancel between the two sides.
        combined = np.r_[load, -load]
        self.assertAlmostEqual(combined.sum(), 0.0)
        np.testing.assert_allclose(combined @ np.vstack([GRID, GRID]), 0.0, atol=1e-19)

    def test_no_relative_claim_on_zero_or_uncertain_patch(self):
        for value in (-1.0, 0.0):
            u, r, _, bound = adaptive_load(np.full((2, 15), value), MAP, depths=(0,))
            self.assertIsNone(bound)
            self.assertFalse(u.any())
            self.assertEqual(r == 0, value < 0)
            self.assertEqual(distance(u, u, r)[2:], (None, None))
        force = np.ones(25)
        self.assertEqual(distance(force, -force, 0.0), (10.0, 10.0, 2.0, 2.0))

    def test_reject_bad_input(self):
        for data in (np.zeros((1, 15)), np.full((2, 15), np.nan)):
            with self.assertRaises(ValueError):
                integrate_load(data)
        for depths in ((), (2, 2), (4, 2), (0, 11)):
            with self.assertRaises(ValueError):
                adaptive_load(np.ones((2, 15)), MAP, depths=depths)
        with self.assertRaises(ValueError):
            assemble(np.ones((2, 15)), np.zeros_like(MAP))

    def test_local_pad_keeps_the_same_force(self):
        p = coefficients(0.01 - ((XY - 0.5) ** 2).sum(axis=-1))
        f, local = integrate_load(p, 7)
        g, whole = integrate_load(p, 7, whole_pad=True)
        np.testing.assert_array_equal(f, g)
        self.assertLess(local, whole)
        self.assertLessEqual(whole - local, ROUND_M)
