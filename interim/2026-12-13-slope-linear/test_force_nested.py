"""Exercise transverse line control independently of the original convergence gate."""

import math
import unittest

import numpy as np
from force_gravity import PARENT
from force_nested import SPAN, metrics, next_fraction, refine
from force_nested_audit import fixed
from force_partial import proposal
from scipy.sparse import csr_matrix


class Sample:
    def __init__(self, block=False):
        self.count = 0
        self.block = block

    def sample(self, x, tangent=False):
        a = csr_matrix([[1.0, 4.0], [-2.0, 1.0]])
        b = np.array([0.006, 0.003]) - a @ x
        row = {"id": self.count}
        self.count += 1
        if self.block and self.count > 1:
            return row, None, None
        return row, a if tangent else None, b


class Constrained(unittest.TestCase):
    def setUp(self):
        self.zero = np.zeros(2)
        self.u = np.array([1.0, 0.0])
        self.v = np.array([0.0, 1.0])
        self.axes = (self.zero, self.v, self.u)
        self.log = []

    def trial(self, worker):
        return refine(
            worker, self.zero, 1.0, (self.zero, 1.0), self.axes, 0, self.log.append
        )

    def test_fixed_amplitude_unbalanced(self):
        status, (x, item) = self.trial(Sample())
        self.assertEqual(status, "transverse")
        self.assertAlmostEqual(x[1], 0)
        self.assertAlmostEqual(item["along_kn"], 0.0075)
        self.assertAlmostEqual(item["transverse"], 0)
        self.assertGreater(item["ratio"], 1e-8)
        fixed(item, 1.0)
        self.assertTrue(self.log[1]["take"])
        for wrong in (
            {"progress": PARENT},
            {"ratio": 1e-12},
            {"along_kn": -1.0},
            {"status": "correct"},
        ):
            with self.assertRaises(ValueError):
                fixed(item | wrong, 1.0)

    def test_shortage_does_not_produce_an_endpoint(self):
        status, x = self.trial(Sample(True))
        self.assertEqual(status, "no_decrease")
        self.assertIsNone(x)
        self.assertFalse(any(row.get("take") for row in self.log))

    def test_uncovered_line_budget(self):
        w = Sample()
        w.count = 500
        self.assertEqual(self.trial(w), ("budget", None))

    def test_body_force_sign(self):
        b = np.array([1.0, 2.0])
        r, values = metrics(b, PARENT, self.u, np.array([2.0, 0.0]), 1.0)
        np.testing.assert_allclose(r, b + [2 * SPAN, 0])
        self.assertAlmostEqual(values["ratio"], math.hypot(1 + 2 * SPAN, 2))
        self.assertEqual(values["transverse"], 2.0)

    def test_load_bracket(self):
        r = {1.0: (None, {"along_kn": 3.0})}
        self.assertEqual(next_fraction(r), 0.5)
        r[0.5] = (None, {"along_kn": 1.0})
        self.assertEqual(next_fraction(r), 0.0)
        r[0.0] = (None, {"along_kn": -1.0})
        self.assertEqual(next_fraction(r), 0.25)
        r[0.0] = (None, {"along_kn": 2.0})
        self.assertIsNone(next_fraction(r))

    def test_amplitude_sign_bracket_beats_stiffness_flip(self):
        self.assertEqual(proposal({0.0: (2.0, 1.0)}, 0.0), 150.0)
        self.assertIsNone(proposal({0.0: (2.0, 1.0), 20.0: (1.0, -1.0)}, 20.0))
        self.assertAlmostEqual(
            proposal({0.0: (2.0, 1.0), 20.0: (-2.0, -1.0)}, 20.0), 10.0
        )
        self.assertIsNone(proposal({40.0: (2.0, 0.0)}, 40.0))
