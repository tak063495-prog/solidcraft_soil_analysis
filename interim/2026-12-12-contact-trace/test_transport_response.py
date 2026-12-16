"""Regression checks for the projected feedback estimate."""

import copy
import unittest

import chain_balance as c
import direction_balance as db
import numpy as np
from refine_856 import reassess
from transport_response import B, directions, gains, improve


class ProjectionTests(unittest.TestCase):
    def test_feedback_applied_before_857(self):
        self.verify_feedback(857, db.REFINED_856_HASH, 47199670, 47203068)

    def test_feedback_applied_before_858(self):
        self.verify_feedback(858, db.REFINED_857_HASH, 50612146, 50615670)

    def verify_feedback(self, step, head, plus, minus):
        from unittest.mock import patch

        import feedback_857 as fb

        source, _, _, file, _ = fb.records(step)
        proof = c.load(source)
        other = 858 if step == 857 else 857
        with self.assertRaises(ValueError):
            fb.verified(proof, other)
        wrong = c.load(file)
        wrong["plus"]["terms"][-1]["original"][0] += 1
        with self.assertRaises(ValueError):
            fb.merge(proof, wrong, step)
        with patch("sliding_transport.transport", return_value=proof):
            checked = db.checked_transport(None, step, head)
            for side, upper in [("plus", plus), ("minus", minus)]:
                item = checked[side]
                prior = proof["sides"][side]
                self.assertEqual(item["sector_incoming"], prior["incoming"])
                self.assertEqual(item["history_upper"], upper)
                self.assertLess(upper, prior["history_upper"])
                x = db.apply_transport(
                    checked, side, np.array(prior["old_incoming"], object)
                )
                self.assertEqual(x.tolist(), item["incoming"])
            proof["sides"]["plus"]["incoming"][0] += 1
            with self.assertRaises(ValueError):
                db.checked_transport(None, step, head)

    def test_rectangle_encloses_projected_responses(self):
        rng = np.random.default_rng(856)
        corners = directions(4 * B // 10, 7 * B // 10)
        for _ in range(32):
            m = rng.integers(-2000, 2001, size=(3, 2)).astype(object)
            err = rng.integers(0, 4, size=(3, 2)).astype(object)
            r, s, _ = gains(m, err, corners)
            for slope in np.linspace(0.4, 0.7, 23):
                a, b = np.array([1, slope]) / np.hypot(1, slope)
                t, u, z = (m + rng.uniform(-1, 1, (3, 2)) * err).astype(float)
                self.assertLessEqual(np.linalg.norm(a * t + b * u + 1.5 * z), r)
                self.assertLessEqual(np.linalg.norm(-b * t + a * u), s)
        with self.assertRaises(ValueError):
            directions(0, B)

    def test_fallback_and_rounding(self):
        old = np.array([200, 90], object)
        first = np.array([11, 100], object)
        matrices = np.zeros((3, 2, 2), object)
        matrices[:, 0, 0] = [1, B, B // 4]
        result, bound, _ = improve(old, first, matrices, 2, B // 2)
        # Iterating from above stops at 11 + ceil(23/2) = 23.
        self.assertEqual(bound.tolist(), [23, 90])
        self.assertEqual(
            result.tolist(), [11 * (B // 2) + 23 * (B // 4) // 2, 90 * (B // 2)]
        )
        matrices[1, 0, 0] = -1
        with self.assertRaises(ValueError):
            improve(old, first, matrices, 2, B // 2)

    def test_archived_update(self):
        raw = c.load(c.output(856))
        revised = c.load(db.prior_files(857)[856])
        proofs = {side: item["feedback"] for side, item in revised["sides"].items()}
        self.assertEqual(reassess(raw, proofs), revised)
        for side in proofs:
            bad = copy.deepcopy(proofs)
            bad[side]["terms"][0]["scaled"][0] += B
            with self.assertRaises(ValueError):
                reassess(raw, bad)
            bad = copy.deepcopy(proofs)
            bad[side]["side"] = "invalid"
            with self.assertRaises(ValueError):
                reassess(raw, bad)
