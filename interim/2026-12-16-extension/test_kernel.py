"""Cross-check quartic disk returns using exact moments and the older angular enclosure."""

import math
import tempfile
import unittest
from pathlib import Path

# kernel adds the pinned contact sources to the import path.
import branch_integral
import kernel
import numpy as np
from patch_moments import DEN, gram
from slip_chain import compile_program, invoke


def intersects(a, b):
    # Round each Euclidean distance up before summing.
    total = 0
    for x, y in (a[2] - b[2]).T:
        v = x * x + y * y
        total += math.isqrt(v) + int(math.isqrt(v) ** 2 < v)
    return total <= a[1] + b[1]


class Quartic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = tempfile.TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        root = Path(folder.name)
        cls.fast, cls.executor = kernel.build(root)
        sub = root / "baseline"
        sub.mkdir()
        cls.baseline = compile_program(sub, kernel.code(0))[0]

    def test_polynomial_force(self):
        # Trial directions stay parallel to (3,4). The final radius is 6*r.
        # The exact accumulated slip is a multiple of a nonconstant P4 polynomial.
        r = np.asarray([10**12 * (100 + ((7 * j) % 13)) for j in range(15)], object)
        for count in (1, 32, 33, 34, 64):
            path = [
                np.stack([3 * (k + 8) * r, 4 * (k + 8) * r, 4 * r])
                for k in range(count)
            ]
            v, e, t = invoke(self.fast, [path], 3, 8)[0]
            self.assertEqual(v, 1)
            exact = (
                np.outer(np.array([3, 4], object), (5 * (count + 7) - 6) * r) @ gram()
            )
            diff = t * (5 * DEN) - exact
            total = sum(math.isqrt(x * x + y * y) + 1 for x, y in diff.T)
            self.assertLessEqual(total, 5 * DEN * e)
            self.assertLess(e, 2000)

    def test_overlap(self):
        rng = np.random.default_rng(862)
        examples = []
        for n in (1, 6, 33):
            arr = rng.integers(-200000000000, 200000000000, (3, 15)).astype(object)
            path = [
                arr + np.array([70 + i, 34 + 2 * i, 32], object)[:, None] * 10**14
                for i in range(n)
            ]
            examples.append(path)
        for a, b in zip(
            invoke(self.fast, examples, 4, 8),
            invoke(self.baseline, examples, 4, 8),
            strict=True,
        ):
            self.assertTrue(intersects(a, b))
            self.assertLessEqual(a[0], b[0])
        # The new shortcut only applies to sufficiently smooth fields.
        path = [
            np.array([70 + i, 34 + 2 * i, 32], object)[:, None] * 10**14
            + np.array(kernel.POWERS, object).T * 10**10
            for i in range(33)
        ]
        a = invoke(self.fast, [path], 4, 8)[0]
        b = invoke(self.baseline, [path], 4, 8)[0]
        self.assertTrue(intersects(a, b))
        self.assertEqual(a[0], 1)
        self.assertLess(a[1], b[1])

    def test_switch_and_stick(self):
        t = np.array([30, 0, 20], object)[:, None] * np.ones((3, 15), object) * 10**11
        t[0] += np.arange(-7, 8).astype(object) * 10**10
        for x in ([t], [t, t], [t // 2, t]):
            new = invoke(self.fast, [x], 3, 6)[0]
            old = invoke(self.baseline, [x], 3, 6)[0]
            self.assertTrue(intersects(new, old))
        t[0] = 0
        _, err, mom = invoke(self.fast, [[t] * 33], 3, 6)[0]
        self.assertEqual(err, 99)
        np.testing.assert_array_equal(mom, 0)

    def test_reject_bad_tail(self):
        b = np.ones((2, 3, 15), object)
        bad = b.copy()
        bad[1, 2, 0] = -1
        for blocks, flag in (
            ([b] * 32 + [bad], True),
            ([b] * 33, False),
            ([b] * 65, True),
        ):
            with self.assertRaises(ValueError):
                branch_integral.integrate(self.fast, blocks, 4, 9, extended=flag)
        self.assertEqual(self.executor, kernel.EXECUTOR)
        self.assertIn(b"(1..=32)", kernel.fast_chain.code())


if __name__ == "__main__":
    unittest.main()
