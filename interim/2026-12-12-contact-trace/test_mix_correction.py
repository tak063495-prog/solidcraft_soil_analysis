"""Anderson proposals, rounding, and fallback without changing the force test."""

import unittest
from fractions import Fraction

from chain_balance import solve
from mix_correction import Mixer


class TestMixer(unittest.TestCase):
    def test_scalar(self):
        state = Mixer(1000)
        a = state.propose([0], [24])
        self.assertEqual(a, [24])
        # F(x)=24+x/4 has a fixed point at 32.
        self.assertEqual(state.propose(a, [6]), [32])
        self.assertEqual(state.weights, [[0, 1], [1, 3]])
        self.assertEqual(state.propose([32], [0]), [32])

    def test_safeguards(self):
        for a, b, w, out in (
            (10, 10, 0, 20),
            (10, 11, 0, 21),
            (10, -1, 0, 9),
            (10, 9, 1, 28),
            (60, 30, 0, 90),
        ):
            m = Mixer(100)
            m.propose([0], [a])
            self.assertEqual(m.propose([a], [b]), [out])
            self.assertEqual(m.weights[-1], [w, 1])
        for bad in (0, -10, 0.5, True):
            with self.assertRaises(ValueError):
                Mixer(bad)
        for a, b in (
            ([], []),
            ([1], [1, 2]),
            ([1.0], [0]),
            ([0], [False]),
            ([50], [51]),
        ):
            with self.assertRaises(ValueError):
                Mixer(100).propose(a, b)
        with self.assertRaises(ValueError):
            m.propose([0, 0], [0, 0])

    def test_vector_minimum(self):
        x = [12, -8, 6]
        y = [3, -5, -1]
        m = Mixer(100)
        m.propose([0] * 3, x)
        m.propose(x, y)
        weight = Fraction(*m.weights[-1])

        def length(w):
            return sum((b + w * (b - a)) ** 2 for a, b in zip(x, y, strict=True))

        self.assertTrue(0 < weight < 1)
        for j in range(101):
            self.assertLessEqual(length(weight), length(Fraction(j, 100)))

    def test_unmixed_previous_and_sign(self):
        for s in (1, -1):
            m = Mixer(200)
            m.propose([0], [48 * s])
            self.assertEqual(m.propose([48 * s], [16 * s]), [72 * s])
            self.assertEqual(m.propose([72 * s], [8 * s]), [96 * s])
            self.assertEqual(m.weights, [[0, 1], [1, 2], [1, 1]])

    def test_plateau(self):
        m = Mixer(100)
        m.propose([0], [3])
        self.assertEqual(m.propose([3], [1]), [4])
        self.assertEqual(m.weights[-1], [1, 2])
        self.assertEqual(m.propose([4], [0]), [4])

    def test_depth_change_resets_mix(self):
        mixer = Mixer(100)
        mixer.propose([0], [32], depth=10)
        self.assertEqual(mixer.propose([32], [8], depth=11), [40])
        self.assertEqual(mixer.propose([40], [4], depth=11), [48])
        self.assertEqual(mixer.propose([48], [2], depth=12), [50])
        self.assertEqual(mixer.weights, [[0, 1], [0, 1], [1, 1], [0, 1]])
        with self.assertRaises(ValueError):
            mixer.propose([50], [1], depth=-1)
        for opt in (
            {"seed": {}, "extra_step": True, "update_depths": (11,)},
            {"extra_step": False, "update_depths": (11,)},
            {"extra_step": True},
        ):
            with self.assertRaisesRegex(ValueError, "fresh correction"):
                solve(*([None] * 8), accelerate=True, **opt)
