import unittest

import numpy as np
from depth_parity import OUT, comparison, report, split


class DepthParityTests(unittest.TestCase):
    def test_invariant_to_translation_and_depth_reversal(self):
        field = np.array([[[2.0, 0.0]], [[0.0, 3.0]], [[-2.0, 0.0]]])
        data = split(field, 100.0)
        self.assertEqual(split(field[::-1] + 1e12, 100.0), data)
        self.assertAlmostEqual(data["odd_share_of_centered_squares"], 8 / 14)
        self.assertIsNone(data["hypothetical_max_odd_fraction_fixed_even"])
        self.assertEqual(data["measured_exceeding_nodes"], [1])
        empty = split(np.zeros_like(field), 1.0)
        self.assertIsNone(empty["odd_share_of_centered_squares"])
        self.assertEqual(empty["hypothetical_max_odd_fraction_fixed_even"], 1.0)

    def test_binding_plane_can_be_either_endpoint_or_midpoint(self):
        for x, y, bound in [(0.0, 0.0, 0.5), (0.8, 0.0, 0.2), (0.0, 0.96, 0.28)]:
            for sign in (1, -1):
                field = np.array([[[1.0, 0.0]], [[sign * x, y]], [[-1.0, 0.0]]])
                data = split(field, 100.0)
                self.assertAlmostEqual(
                    data["hypothetical_max_odd_fraction_fixed_even"], bound
                )

    def test_measured_failure_is_retained(self):
        data = report()
        self.assertEqual(data, comparison.read(OUT))
        level = data["levels"][-1]
        self.assertFalse(level["measured_depth_passed"])
        self.assertEqual(level["measured_exceeding_nodes"], [102])
        self.assertEqual(level["max_midpoint_node"], 92)
        self.assertGreater(level["odd_share_of_centered_squares"], 0.96)
        self.assertAlmostEqual(
            level["hypothetical_max_odd_fraction_fixed_even"], 0.570219, places=6
        )
