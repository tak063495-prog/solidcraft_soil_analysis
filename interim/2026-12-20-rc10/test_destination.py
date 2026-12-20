"""Check target-only transport and the four-child integration rule."""

import copy
import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))
from history import c, records, verified

# isort: split
from feedback_857 import merge
from tail import B, coefficients_over_time, st, up

# isort: split
from whole import cycle, fine, setup


class Rule(unittest.TestCase):
    def test_target_operator(self):
        t = np.array(
            [
                [[1000 + 30 * i] * 15, [500 + 15 * i] * 15, [500 - i] * 15]
                for i in range(7)
            ],
            object,
        )
        err = np.zeros(15, object)
        old_sine, old_loss, old_lower = coefficients_over_time(t, err)
        sine, loss, lower, upper = coefficients_over_time(t, err, destination=True)
        rho, _, _ = st.rates(t, err, local=True, angular=True)
        np.testing.assert_array_equal(loss, old_loss)
        self.assertEqual(lower, old_lower)
        prod = B
        for i in reversed(range(len(rho))):
            prod = up(prod * rho[i], B)
            self.assertEqual(sine[i], up(prod * old_sine[i], B))
            self.assertEqual(upper[i], up(prod * loss[i], B))
            self.assertLessEqual(lower[i], upper[i])
            self.assertLess(upper[i], loss[i])

    def test_specific_target_required(self):
        for step in (878, 879, 880):
            source, _, _, feedback, _ = records(step)
            pre = c.load(source)
            verified(pre, step)
            invalid = copy.deepcopy(c.load(feedback))
            invalid["minus"]["target_only"] = step < 879
            with self.assertRaises(ValueError):
                merge(pre, invalid, step)

    def test_open_mass_and_force(self):
        for side in ("plus", "minus"):
            state, _ = setup(side, 8, "split")
            g, _, _, _, h, w, _, M, _, _ = state
            self.assertEqual(len(w), 10640)
            self.assertGreater(min(w), 0)
            ix = cycle.faces(g, side)
            rng = np.random.default_rng(1217)
            y = rng.normal(0, 2e-5, 75)
            y[2::3] += 1.8e-5
            previous = rng.normal(0, 1e-5, (len(w), 3))
            prev_tau = np.zeros((len(w), 2))
            end = h @ y.reshape(25, 3)
            self.assertGreater((end[:, 2] >= 0).mean(), 0.5)
            self.assertLess((end[:, 2] >= 0).mean(), 1)
            for width in (1.0, 2e-5):
                counts = cycle.count_steps(previous, end, width)
                force = cycle.material(previous, end, prev_tau, counts)[0]
                expected = h.T @ (w[:, None] * (end[:, :2] - force[:, :2] / cycle.KT))
                actual = fine.force(
                    h, w, y, previous, prev_tau, width, ix, M, use_mass=True
                )
                np.testing.assert_allclose(
                    actual.reshape(25, 3)[:, :2], expected, atol=1e-18, rtol=1e-12
                )


if __name__ == "__main__":
    unittest.main()
