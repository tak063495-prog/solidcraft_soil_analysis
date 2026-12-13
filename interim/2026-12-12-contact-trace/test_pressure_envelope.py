"""Known moments, vanishing force and the off-center sliding contact records."""

import json
import unittest
from itertools import permutations
from pathlib import Path

import numpy as np
from normal_opening import ROUND_M, affine_positive
from pressure_envelope import affine_moments, envelope
from pressure_resolution import intersection, render, table
from test_normal_opening import polynomial


class Envelope(unittest.TestCase):
    def test_archived_pressure_bounds(self):
        folder = Path(__file__).parent
        report, rows = render()
        self.assertEqual(
            report, json.loads((folder / "pressure-resolution.json").read_bytes())
        )
        self.assertEqual(
            table(rows, all_steps=True).encode(),
            (folder / "pressure-resolution.csv").read_bytes(),
        )
        for side in ("minus", "plus"):
            record = report[side]
            self.assertEqual(record["count"], 182)
            self.assertEqual(record["depth10_smaller_than_old"], 182)
            self.assertEqual(record["q6_comparable"], 160)
            self.assertLess(record["maximum"]["joint_diagonal_m"]["value_m"], 1.05e-5)
        with self.assertRaises(ValueError):
            intersection(np.zeros((2, 2)), np.ones((2, 2)))

    def test_positive_and_negative_planes_recover_signed_moments(self):
        rows = np.asarray(
            [
                p
                for tri in (
                    (0, 0, 0),
                    (0, 1, 1),
                    (-1, 0, 2),
                    (-4, -1, 3),
                    (-1, 2, 1e-12),
                    (-1, 1, 2),
                    (-3, -2, -1),
                )
                for p in permutations(tri)
            ],
            dtype=float,
        )
        moments = affine_moments(rows)
        self.assertTrue((moments >= 0).all())
        np.testing.assert_allclose(
            moments.sum(axis=1), affine_positive(rows)[1], rtol=1e-14, atol=0
        )
        np.testing.assert_allclose(
            moments - affine_moments(-rows),
            (rows.sum(axis=1, keepdims=True) + rows) / 12,
            atol=1e-15,
            rtol=0,
        )

    def test_affine_centroid_at_depth_zero(self):
        for cut in (0.01, 0.4, 0.99):
            box = envelope(polynomial(lambda x, y, shift=cut: x - shift), 0)
            goal = np.array([(2 + cut) / 3, 0.5])
            self.assertTrue(np.all((box[:, 0] <= goal) & (goal <= box[:, 1])))
            self.assertLess(np.max(box[:, 1] - box[:, 0]), 1e-10)

    def test_small_contact_inside_a_face(self):
        xy = np.array([0.62, 0.218])
        f = polynomial(
            lambda x, y: (0.06**2 - (x - xy[0]) ** 2 - (y - xy[1]) ** 2) * 0.0001
        )
        self.assertIsNone(envelope(f, 0))
        previous = 1.0
        for depth in (5, 7, 9):
            box = envelope(f, depth)
            self.assertTrue(np.all((box[:, 0] <= xy) & (xy <= box[:, 1])))
            width = float(np.linalg.norm(np.diff(box)))
            self.assertLess(width, previous)
            previous = width

    def test_abstain_when_contact_is_uncertain_or_absent(self):
        for fill in (-1.0, 0.0, ROUND_M):
            self.assertIsNone(envelope(np.full((2, 15), fill)))
        with self.assertRaises(ValueError):
            envelope(np.full((2, 15), np.nan))
