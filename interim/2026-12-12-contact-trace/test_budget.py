import base64
import itertools
import math
import unittest

import numpy as np
from budget_rule import positive_rule, replay, six, verify_budget
from budget_tree import MAX, ROOTS, blocks, choose, pack, parts, unpack
from slip_area import RATIO


class BudgetTest(unittest.TestCase):
    def test_saved_both_paths(self):
        data = verify_budget()
        mesh = data["mesh"]
        self.assertEqual(sum(mesh["leaves"]), 58109)
        self.assertEqual(mesh["points"], 342336)
        self.assertEqual(mesh["skipped_m2"], 0.6933517456054688)
        for case, n, count, worst in (
            ("minus", 21, 19, 849),
            ("plus-860", 31, 22, 860),
        ):
            rows = data["series"][case]["rows"]
            measured = [r for r in rows if r["within"] is not None]
            self.assertEqual(len(measured), n)
            self.assertEqual(
                sum(r["inside_continuous_prefix"] for r in measured), count
            )
            self.assertEqual(
                max(measured, key=lambda r: r["relative_upper"])["step"], worst
            )
            self.assertTrue(
                all(r["relative_upper"] <= 0.001 and r["within"] for r in measured)
            )

    def test_partition(self):
        rng = np.random.default_rng(2911)
        codes = ROOTS.copy()
        for _ in range(38):
            i = rng.integers(len(codes))
            codes = np.r_[np.delete(codes, i), 4 * codes[i] + np.arange(4)]
        rng.shuffle(codes)
        skipped = rng.random(len(codes)) > 0.7
        encoded = pack(codes, skipped)
        leaves, empty = unpack(encoded)
        self.assertEqual(
            dict(zip(leaves, empty, strict=True)),
            dict(zip(codes, skipped, strict=True)),
        )
        self.assertEqual(encoded, pack(leaves, empty))
        self.assertEqual(sum(a.sum() for _, _, _, a in blocks(leaves)), 1)
        with self.assertRaises(AssertionError):
            pack(np.array([2, 2]), np.zeros(2, dtype=bool))
        for bad in ([], [0], [1, 0, 1, 1, 1], [0, 0, 0], [0, MAX + 1]):
            with self.assertRaises(ValueError):
                unpack(base64.b64encode(bytes(bad)))

    def test_choose(self):
        costs = np.array([[0.1, 0.9], [0.56, 0.56]])
        np.testing.assert_array_equal(choose(ROOTS[::-1], costs), [1])
        self.assertFalse(choose(ROOTS, costs * 0.5).size)
        last = ROOTS * 4**MAX
        self.assertTrue((parts(last)[1] == MAX).all())
        self.assertFalse(choose(last, costs).size)

    def test_moments(self):
        weights, coords, _ = positive_rule()
        self.assertTrue((coords > 0).all() and (weights > 0).all())
        for a in itertools.product(range(5), repeat=3):
            if sum(a) <= 4:
                mean = weights @ (coords**a).prod(axis=1)
                exact = (
                    2
                    * math.prod(math.factorial(i) for i in a)
                    / math.factorial(2 + sum(a))
                )
                self.assertAlmostEqual(mean, exact, delta=2e-15)

    def test_sliding_reversal_and_omission(self):
        jumps = np.zeros((3, 2, 15, 3))
        jumps[..., 2] = -1 / RATIO
        jumps[:, 0, :, 0] = np.array([3.0, 2.1, -1.0])[:, None]
        radii = np.zeros(3)
        block = next(blocks(ROOTS))[2]
        q = six(block, jumps[:, 0], radii, positive_rule())
        np.testing.assert_allclose(
            q[:, 0], [[2, 0], [2, 0], [0, 0]], rtol=0, atol=1e-14
        )
        paths = [(jumps, radii, None)]
        for empty in ([True, False], [False, False], [True, True]):
            with self.assertRaises(AssertionError):
                replay(paths, ROOTS, np.array(empty))
        (result,) = replay(paths, ROOTS, np.array([False, True]))
        np.testing.assert_allclose(result[:, 4:6], q[:, 0] / 2, atol=1e-14)


if __name__ == "__main__":
    unittest.main()
