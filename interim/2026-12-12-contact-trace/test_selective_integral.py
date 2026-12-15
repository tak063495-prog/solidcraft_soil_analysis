"""Independent checks of mixed-depth subdivision and its audit trail."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from branch_integral import combine, integrate, partition
from selective_integral import compatible, priority, substitute
from slip_chain import build, invoke


class Selection(unittest.TestCase):
    def test_cost_order_and_stable_ties(self):
        answers = [
            (100, 100, None),
            (10, 50, None),
            (5, 25, None),
            (5, 25, None),
            (30, 100, None),
        ]
        self.assertEqual(priority(answers), [4, 1, 2, 3])
        self.assertEqual(priority([(7, 1, None)] * 6), [0, 1, 2, 3])
        self.assertEqual(priority([(4, 0, None)]), [])
        self.assertEqual(priority([]), [])
        for n, e in ((0, 1), (True, 1), (1, -1), (1, 0.5)):
            with self.assertRaises(ValueError):
                priority([(n, e, None)])

    def test_strict_selection_and_overlap(self):
        x = np.zeros((2, 15), object)
        y = x.copy()
        y[:, 0] = [3, 4]
        a, b = (1, 4, x), (2, 1, y)
        audit = {}
        out = substitute([a] * 3, lambda ids: [b, (7, 4, y)], audit)
        self.assertIs(out[0], b)
        self.assertIs(out[1], a)
        self.assertIs(out[2], a)
        self.assertEqual(audit["retained"], [0])
        self.assertEqual(audit["refined_error"], 9)
        self.assertEqual(audit["additional_visits"], 9)
        with self.assertRaises(ValueError):
            substitute([], lambda ids: [], audit)
        y[:, 1] = [1, 0]
        with self.assertRaisesRegex(ValueError, "disjoint"):
            compatible(a, b)
        with self.assertRaises(ValueError):
            substitute([a], lambda ids: [], {})
        with self.assertRaises(ValueError):
            substitute([a], lambda ids: [(1, -1, x)], {})
        with self.assertRaises(ValueError):
            compatible(a, (2, 2, y.astype(float)))

    def test_selective_matches_individual_restrictions(self):
        fields = np.zeros((2, 3, 15), object)
        fields[:, 2, :] = 10**12
        fields[0, 0, 0] = 240 * 10**10
        fields[1, 1, 14] = 210 * 10**10
        indices = np.array([range(15), range(10, 25)])
        leaves = []
        roots = [partition([v], 5, leaves) for v in fields]
        self.assertTrue(3 < len(leaves) < 100)
        with TemporaryDirectory() as temp:
            exe, _ = build(Path(temp), angular=True)

            # Independently integrate ALL original and deeper patches.
            def batch(d):
                return [(n, e - 3, m) for n, e, m in invoke(exe, leaves, d, d + 2)]

            old, new = batch(1), batch(2)

            def expect(rows, answers):
                for root, r in zip(roots, rows, strict=True):
                    n, e, m = combine(root, answers)
                    self.assertEqual(r[:2], (n, e + 3))
                    np.testing.assert_array_equal(r[2], m)

            observed = []

            def pilot(rows, bounds, proof, audit):
                self.assertEqual(len(proof), 1)
                self.assertTrue(0 < bounds[1][1] <= bounds[1][0])
                expect(rows, old)
                observed.append(audit)

            for workers in (1, 3):
                proof = []
                rows, bounds = integrate(
                    exe,
                    [fields],
                    6,
                    8,
                    depth=5,
                    workers=workers,
                    indices=indices,
                    gram=True,
                    compare=True,
                    witness=proof,
                    adaptive=pilot,
                )
                self.assertTrue(0 < bounds[1][1] <= bounds[1][0])
                self.assertEqual(len(proof), 1)
                item = observed[-1]
                self.assertEqual(item["selected"], priority(old))
                self.assertGreaterEqual(
                    3 * item["selected_error"], 2 * item["patch_error"]
                )
                self.assertLess(item["refined_error"], item["patch_error"])
                self.assertLess(len(item["retained"]), len(old))
                expected = [
                    new[i] if i in item["selected"] and new[i][1] < a[1] else a
                    for i, a in enumerate(old)
                ]
                expect(rows, expected)
                self.assertEqual(
                    item["additional_visits"], sum(new[i][0] for i in item["selected"])
                )
            self.assertEqual(observed[0], observed[1])
            from unittest.mock import patch

            kept = []

            def finish(rows, bounds, witness, audit):
                kept.append((rows, bounds, witness))
                return False

            with patch(
                "branch_integral.substitute",
                side_effect=AssertionError("unnecessary second pass"),
            ):
                proof = []
                rows, bounds = integrate(
                    exe,
                    [fields],
                    6,
                    8,
                    depth=5,
                    workers=2,
                    indices=indices,
                    gram=True,
                    compare=True,
                    witness=proof,
                    adaptive=finish,
                )
                self.assertIs(rows, kept[0][0])
                self.assertIs(bounds, kept[0][1])
                self.assertIs(proof[0], kept[0][2][0])
                expect(rows, old)
            with self.assertRaises(ValueError):
                integrate(exe, [fields], 6, 8, adaptive=pilot)
            with self.assertRaises(ValueError):
                integrate(
                    exe,
                    [fields],
                    6,
                    20,
                    depth=5,
                    indices=indices,
                    gram=True,
                    compare=True,
                    witness=[],
                    adaptive=pilot,
                )

            def stop(*args):
                raise InterruptedError("pilot differs")

            with self.assertRaisesRegex(InterruptedError, "pilot differs"):
                integrate(
                    exe,
                    [fields],
                    6,
                    8,
                    depth=5,
                    indices=indices,
                    gram=True,
                    compare=True,
                    witness=[],
                    adaptive=stop,
                )
