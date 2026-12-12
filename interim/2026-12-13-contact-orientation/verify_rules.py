"""Verify the active trace construction separately from the force solution."""

import json
import sys
import unittest
from copy import deepcopy
from itertools import permutations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.with_name("2026-12-12-contact-order")))
from run import geometry, ref, rules


def inputs():
    return [
        json.loads((ref.ROOT / "examples" / (s + ".json")).read_bytes())
        for s in (
            "joint-water-column-tet10-mesh",
            "ground-joint-water-mc",
            "stages-joint-water-cycle",
        )
    ]


class Rules(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.original = inputs()
        cls.cases = {
            r: rules.build(cls.original, 4, 12, r, geometry) for r in rules.RULES
        }

    def test_same_bulk_and_square_moments(self):
        self.assertEqual(inputs(), self.original)
        base = self.cases["duffy"]
        for rule, g in self.cases.items():
            with self.subTest(rule=rule):
                for key in ("k", "constraint", "initial", "nodes"):
                    np.testing.assert_array_equal(getattr(g, key), getattr(base, key))
                np.testing.assert_allclose(base.load, g.load, atol=1e-11, rtol=0)
                self.assertEqual(len(g.area), 864 if rule == "symmetric" else 288)
                self.assertTrue((g.area > 0).all())
                np.testing.assert_allclose(
                    np.bincount(g.parents, weights=g.area),
                    [0.5, 0.5],
                    rtol=0,
                    atol=1e-13,
                )
                np.testing.assert_allclose(g.positions[:, 2], 0.5, atol=1e-14, rtol=0)
                x, y = g.positions[:, :2].T
                for i in range(11):
                    for j in range(11 - i):
                        self.assertLess(
                            abs(g.area @ (x**i * y**j) - 1 / ((i + 1) * (j + 1))), 1e-13
                        )

    def test_union_equals_average_of_rotated_rules_on_a_nonsmooth_field(self):
        def sample(g):
            x, y = g.positions[:, :2].T
            # Off-axis interface so permutation errors do not cancel.
            return g.area @ np.maximum(x + 0.4 * y - 0.57, 0)

        vals = [sample(self.cases[k]) for k in ("duffy", "rotate-1", "rotate-2")]
        self.assertGreater(max(vals) - min(vals), 1e-6)
        self.assertAlmostEqual(
            sample(self.cases["symmetric"]), sum(vals) / 3, places=14
        )

    def test_symmetric_trace_independent_of_vertex_order(self):
        (joint,) = self.original[2]["joint_system"]["joints"]
        faces = joint["side_a"]
        expected = self.cases["symmetric"]
        for p in permutations(range(3)):
            source = deepcopy(self.original)
            a, b = source[0]["face_sets"][faces]
            source[0]["face_sets"][faces] = [
                [a[i] for i in p],
                [b[i] for i in reversed(p)],
            ]
            g = rules.build(source, 4, 12, "symmetric", geometry)
            for key in ("scalar_c", "area", "positions", "parents"):
                np.testing.assert_array_equal(getattr(g, key), getattr(expected, key))
            for key in ("normal", "mu", "kn", "kt"):
                np.testing.assert_array_equal(
                    getattr(g.system, key), getattr(expected.system, key)
                )

    def test_input_checks(self):
        for q, name in [(0, "duffy"), (10, "other"), (True, "symmetric")]:
            with self.assertRaises(ValueError):
                rules.points(q, name)
        data = deepcopy(self.original)
        (joint,) = data[2]["joint_system"]["joints"]
        tri = data[0]["face_sets"][joint["side_a"]][0]
        tri[0] = tri[1]
        with self.assertRaises(ValueError):
            rules.build(data, 4, 12, "symmetric", geometry)


if __name__ == "__main__":
    unittest.main()
