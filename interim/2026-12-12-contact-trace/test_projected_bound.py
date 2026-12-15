"""Independent checks for tangent-sector propagation at steps 841 through 861."""

import unittest
from fractions import Fraction

import numpy as np
from chain_balance import geometry, integers
from chain_bounds import history_ratio
from direction_balance import PROJECTED, certificate, direction_for
from direction_bound import (
    BITS,
    END,
    PREFIX_OUT,
    PROJECT_ARCHIVE,
    PROJECT_END,
    PROJECT_OUT,
    attenuate,
    digest,
    load,
    local,
    output,
    projected_rate,
)


def constant(history):
    return np.repeat(np.array(history, dtype=object)[:, :, None], 15, axis=2)


class Sector(unittest.TestCase):
    def test_parallel_changes(self):
        # All tangential terms have slope 1. The projector annihilates
        # the radial direction and leaves only a transverse loss.
        t = constant([[104, 104, 100], [108, 108, 99], [112, 112, 98]])
        zero = np.zeros(15, object)
        # Outward integer length 6, twice the radial change 3.
        rate = local(t, zero, project=True)
        self.assertEqual(rate, (15 * BITS + 308) // 309 + 1)
        self.assertLess(rate, local(t, zero))
        self.assertIsNone(local(t[::-1], zero, project=True))
        with self.assertRaises(ValueError):
            projected_rate(t, np.full(15, 2, object), 15, 294)

    def test_matrix_bound_both_turns(self):
        # Explicit Jacobian for two updates on opposite edges of a
        # Bernstein patch as well as convex combinations in the interior.
        t = constant([[970, 1110, 1000], [1100, 1200, 925], [1250, 1240, 850]])
        t[:, :, 0] = np.array(
            [[1080, 1000, 1000], [1200, 1120, 926], [1240, 1320, 851]]
        )
        t = t * 10**12
        rate = local(t, np.full(15, 10**12, object), project=True)
        self.assertLess(rate, local(t, np.full(15, 10**12, object)))
        turns = []
        for a in np.linspace(0, 1, 41):
            trial = np.asarray((t[:, :, 0] * a + t[:, :, 1] * (1 - a)) / 10**12, float)
            first = trial[1, :2]
            e = first / np.linalg.norm(first)
            r = 1.5 * trial[1, 2]
            next_trial = r * e + trial[2, :2] - first
            f = next_trial / np.linalg.norm(next_trial)
            b = r / np.linalg.norm(first) * (np.eye(2) - np.outer(e, e))
            c = (
                1.5
                * trial[2, 2]
                / np.linalg.norm(next_trial)
                * (np.eye(2) - np.outer(f, f))
            )
            turns.append(e[0] * f[1] - e[1] * f[0])
            self.assertLess(np.linalg.norm(c @ (np.eye(2) - b), 2), rate / BITS)
            self.assertLess(np.linalg.norm(c @ e), rate / BITS)
        self.assertLess(min(turns), 0)
        self.assertGreater(max(turns), 0)

    def test_prefix_certificates(self):
        self.assertEqual(digest(PREFIX_OUT), PROJECTED)
        self.assertEqual(digest(output(END)), PROJECT_ARCHIVE)
        for j in (834, 862):
            with self.assertRaises(ValueError):
                certificate(j)
        self.assertNotEqual(direction_for(END), direction_for(END + 1))
        f, q = integers(geometry().load)
        scale = Fraction(f @ f, q * q)
        for side, anchor in load(output(END))["sides"].items():
            broad = load(PROJECT_OUT)["sides"][side]
            self.assertEqual(broad["rate_ppb"], 14050124)
            self.assertEqual(broad["record"], anchor["record"])
            for step in range(END + 1, PROJECT_END + 1):
                row = certificate(step)[side]
                self.assertEqual(row["record"], anchor["record"])
                self.assertEqual(row["step"], step)
                self.assertTrue(0 < row["rate_ppb"] < row["original_ppb"] < BITS)
                self.assertLessEqual(row["rate_ppb"], broad["rate_ppb"])
                if step == PROJECT_END:
                    for key in ("rate_ppb", "depth", "visits", "possible_cells"):
                        self.assertEqual(row[key], broad[key])
                if step == END + 1:
                    carry = attenuate(
                        np.array(anchor["outgoing"], object), row["rate_ppb"]
                    )
                    self.assertEqual(row["incoming"], carry.tolist())
                    self.assertEqual(
                        row["directional_upper"], history_ratio(carry, scale)
                    )
                    self.assertLessEqual(row["directional_upper"], 14996332)
                else:
                    self.assertNotIn("incoming", row)
