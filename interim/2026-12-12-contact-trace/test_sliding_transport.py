"""Direct checks of the local derivative and the archived 854 transport proof."""

import copy
import unittest
from fractions import Fraction

import numpy as np
from sliding_transport import STEP, B, d, one_projection, propagate, rates, reassess


def tube(samples):
    return np.repeat(np.array(samples, dtype=object)[:, :, None], 15, axis=2)


class ProgressiveSlip(unittest.TestCase):
    def test_exact_collinear_derivative(self):
        # Stationary face. Initial tangent magnitude 50 <= R=60, then 65,
        # 70, 75, 80. The last three trial lengths equal R_previous + 5.
        t = tube([[30, 40, 40], [39, 52, 39], [42, 56, 38], [45, 60, 37], [48, 64, 36]])
        err = np.zeros(15, object)
        q = rates(t * 10**12, err)
        radius = [Fraction(3 * j, 2) for j in range(40, 35, -1)]
        rho = [radius[i] / (65 if i == 1 else radius[i - 1] + 5) for i in range(1, 5)]
        for i, factor in enumerate(q):
            gain = 1 - rho[i]
            for follow in rho[i + 1 :]:
                gain *= follow
            self.assertGreaterEqual(Fraction(factor, B), gain)
            self.assertLess(factor, one_projection(t * 10**12, err)[i])

    def test_turning_path(self):
        data = [[30, 40, 40], [39, 52, 39], [43, 57, 38], [47, 61, 37], [50, 65, 36]]
        err = np.zeros(15, object)
        bounds = rates(tube(data) * 10**13, err)
        # Differentiate the complete two-component return on this single
        # progressive point. The final state itself is held fixed as input.
        sliding = np.zeros(2)
        gains = []
        for x, y, p in data[1:]:
            z = np.array([x, y]) - sliding
            e = z / np.linalg.norm(z)
            tangent = 1.5 * p / np.linalg.norm(z) * (np.eye(2) - np.outer(e, e))
            gains = [tangent @ g for g in gains]
            gains.append(np.column_stack([np.eye(2) - tangent, -e]))
            sliding = np.array([x, y]) - 1.5 * p * e
        for m, b in zip(gains[:-1], bounds, strict=True):
            self.assertLessEqual(np.linalg.norm(m[:, :2], ord=2), b / B)
            self.assertLessEqual(np.linalg.norm(m[:, 2]), b / B)

    def test_inactive_prefix_and_invalid_sector(self):
        q = (
            tube([[9, 12, 40], [12, 16, 39], [15, 20, 38], [45, 60, 37], [48, 64, 36]])
            * 10**9
        )
        err = np.zeros(15, object)
        self.assertEqual(rates(q, err)[:2].tolist(), [0, 0])
        q[-1, 1] = q[-2, 1]
        with self.assertRaises(ValueError):
            rates(q, err)

    def test_cumulative_increments(self):
        # 830 and 831 share a single archive. Use the larger coefficient
        # once, then charge each new contribution only once.
        old = [[B] * 25, [3 * B] * 25, [5 * B + 1] * 25]
        self.assertEqual(propagate(old, [9, 5, 7, 3]).tolist(), [30] * 25)
        with self.assertRaises(ValueError):
            propagate(old[::-1], [9, 5, 7, 3])
        with self.assertRaises(ValueError):
            propagate(old, [9, -5, 7, 3])


class Archive(unittest.TestCase):
    def test_successive_transports(self):
        for step in (855, 856, 857, 858):
            with self.subTest(step=step):
                self.check_history(step)

    def check_history(self, step):
        from chain_bounds import history_ratio
        from direction_balance import (
            apply_transport,
            certificate,
            prior_files,
        )

        g = d.geometry()
        f, q = d.integers(g.load)
        scale = Fraction(f @ f, q * q)
        proof = d.load(d.output(step).with_name(f"transport-{step}.json"))
        prior = prior_files(step)
        head = prior.get(step - 1, d.output(step - 1))
        self.assertEqual((proof["step"], proof["prior"]), (step, d.digest(head)))
        self.assertEqual(set(proof["sides"]), {"plus", "minus"})
        rows = [d.load(prior.get(j, d.output(j))) for j in range(d.STEP + 1, step)]
        for side, item in proof["sides"].items():
            by_step = [r["sides"][side]["outgoing"] for r in rows]
            cert = certificate(step)[side]
            self.assertEqual(cert["record"], item["record"])
            old = d.attenuate(np.asarray(by_step[-1], object), cert["rate_ppb"])
            new = apply_transport(proof["sides"], side, old)
            np.testing.assert_array_equal(propagate(by_step, item["factors_ppb"]), new)
            self.assertEqual(history_ratio(new, scale), item["history_upper"])
            self.assertLess(history_ratio(new, scale), history_ratio(old, scale))

    def test_transport_checked_before_next_solve(self):
        from direction_balance import apply_transport, checked_transport

        old = np.full(25, 5, object)
        self.assertIsNone(checked_transport(None, 854, None))
        self.assertIs(apply_transport(None, "plus", old), old)
        data = {"plus": {"old_incoming": old.tolist(), "incoming": [3] * 25}}
        self.assertEqual(apply_transport(data, "plus", old).tolist(), [3] * 25)
        with self.assertRaises(ValueError):
            apply_transport(data, "plus", old + 1)
        data["plus"]["incoming"][2] = 6
        with self.assertRaises(ValueError):
            apply_transport(data, "plus", old)

    def test_only_final_residual_is_reassessed(self):
        from direction_balance import prior_files

        raw = d.load(d.output(STEP))
        revised = d.load(prior_files(STEP + 1)[STEP])
        proof = {
            "step": STEP,
            "prior": raw["prior"],
            "sides": {side: row["transport"] for side, row in revised["sides"].items()},
        }
        self.assertEqual(reassess(raw, proof), revised)
        for side, r in revised["sides"].items():
            old = raw["sides"][side]
            self.assertEqual(
                {k: v for k, v in r.items() if k not in ("after", "transport")},
                {k: v for k, v in old.items() if k != "after"},
            )
            for k in ("center_floor", "radius_upper", "depth", "last", "visits"):
                self.assertEqual(r["after"][k], old["after"][k])
            self.assertEqual(old["after"]["status"], "unresolved")
            self.assertLessEqual(
                r["after"]["upper"], r["after"]["one_projection_upper"]
            )
            self.assertLess(r["after"]["one_projection_upper"], 10**8)
        damaged = copy.deepcopy(proof)
        damaged["sides"]["plus"]["incoming"][0] += 1
        with self.assertRaises(ValueError):
            reassess(raw, damaged)
