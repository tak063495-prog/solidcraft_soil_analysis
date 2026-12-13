import copy
import unittest

import numpy as np
from closed_audit import GRID, check_widths
from closed_step import NEEDLE, REPLACE, change


def trial(start, end, a, b, accepted=True):
    return {
        "from": start,
        "to": end,
        "accepted": accepted,
        "path": {"masks": [a, b, b]},
    }


class ClosedStep(unittest.TestCase):
    def setUp(self):
        opened = (1 << 32) - 1
        t = (GRID - 1) / GRID
        self.before = [
            trial(i / GRID, (i + 1) / GRID, opened, opened) for i in range(GRID - 2)
        ]
        self.before += [
            trial(t - 1 / GRID, t, opened, 0, False),
            trial(t - 1 / GRID, t, opened, 0),
            trial(t, 1.0, 0, 0),
        ]
        self.after = copy.deepcopy(self.before[:-1])
        self.after.extend(
            trial(t + i / (4 * GRID), t + (i + 1) / (4 * GRID), 0, 0) for i in range(4)
        )
        self.counts = np.zeros(GRID, dtype=int)
        self.counts[-2:] = 32

    def test_exact_patch_scope(self):
        data = ("lead" + NEEDLE + "tail").encode()
        self.assertEqual(change(data), ("lead" + REPLACE + "tail").encode())
        for bad in (data + data, b"other"):
            with self.assertRaises(ValueError):
                change(bad)

    def test_acceptance_is_required_for_closure(self):
        metrics = check_widths(self.before, self.after, self.counts, GRID)
        self.assertEqual(metrics["all_capped_trials"], 4)
        self.assertEqual(metrics["first_changed_trial"], GRID + 1)
        self.assertEqual(metrics["first_changed_from"], (GRID - 1) / GRID)
        self.assertEqual(metrics["maximum_after_full"], 1 / (4 * GRID))
        self.after[-5]["path"]["masks"][0] = 0
        with self.assertRaisesRegex(ValueError, "committed"):
            check_widths(self.before, self.after, self.counts, GRID)

    def test_refuse_overlong_and_early_shortening(self):
        with self.assertRaisesRegex(ValueError, "exceeded"):
            check_widths(self.before, self.before, self.counts, GRID)
        self.after[0]["to"] /= 2
        with self.assertRaisesRegex(ValueError, "counts|closure"):
            check_widths(self.before, self.after, self.counts, GRID)


if __name__ == "__main__":
    unittest.main()
