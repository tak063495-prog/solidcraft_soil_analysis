import unittest

import numpy as np
from paths import compare


def state(factors):
    progress = np.zeros((len(factors), 6))
    progress[:, 0] = 1.0
    progress[:, 5] = factors
    return progress, np.ones((len(factors), 4)), np.ones((661, 2))


class Paths(unittest.TestCase):
    def test_actual_steps(self):
        self.assertEqual(
            compare(state([1.0, 1.1, 1.3]), state([1.0, 1.1, 1.2, 1.3]), 2, 1.3)[
                "step_counts"
            ],
            [1, 2],
        )
        with self.assertRaisesRegex(ValueError, "not refined"):
            compare(state([1.0, 1.1, 1.3]), state([1.0, 1.1, 1.3]), 2, 1.3)
        with self.assertRaisesRegex(ValueError, "endpoint"):
            compare(state([1.0, 1.1, 1.3]), state([1.0, 1.1, 1.2, 1.2999]), 2, 1.3)
        with self.assertRaisesRegex(ValueError, "step size"):
            compare(
                state([1.0, 1.1, 1.2, 1.3]), state([1.0, 1.1, 1.12, 1.15, 1.3]), 2, 1.3
            )

    def test_entire_shared_solution_is_checked(self):
        a = state([1.0, 1.1, 1.3])
        b = state([1.0, 1.1, 1.2, 1.3])
        b[1][1, -1] += 0.1
        with self.assertRaises(AssertionError):
            compare(a, b, 2, 1.3)
