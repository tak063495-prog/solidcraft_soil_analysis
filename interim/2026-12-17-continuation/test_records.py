"""Release-level checks for the fixed mesh and the verification frontier."""

import unittest

from publish_continuation import (
    END,
    FIRST,
    HERE,
    PREVIOUS,
    chain_to,
    read,
    records,
    review,
)

# isort: split
from feedback_857 import PAIRS, verified
from slip_space import LAST, interval


class Continuation(unittest.TestCase):
    def test_release(self):
        rows, s = review()
        self.assertEqual(len(rows), 2 * (END - FIRST + 1))
        self.assertEqual(s["mesh"], read(PREVIOUS / "slope.json")["mesh"])
        self.assertEqual(s["shared_increments"], 53)
        self.assertEqual(s["rust"]["increments"], 68)
        self.assertGreater(s["rust"]["progress"], 0.99945)
        self.assertLess(s["rust"]["progress"], 1.0)
        self.assertLess(s["rust"]["relative_free_residual"], 1.0e-9)

    def test_previous_limits_unchanged(self):
        history, head = chain_to(END)
        for step in range(FIRST, END + 1):
            self.assertEqual(history[step]["prior"], chain_to(step - 1)[1])
            for row in history[step]["sides"].values():
                self.assertEqual(len(row["correction"]), 600)
                self.assertEqual(row["after"]["status"], "below")
                self.assertEqual(
                    row["transport"]["history_upper"], row["after"]["history_upper"]
                )
                self.assertLess(row["after"]["upper"], 10**8)
                self.assertLess(row["factor_ppb"], 10**9)
                self.assertLessEqual(
                    row["change_upper"] + row["corrected_error_upper"], 10**9
                )
        self.assertGreaterEqual(LAST, END + 6)
        # 883 has a transport estimate only. Never count it as a solved endpoint.
        self.assertEqual(LAST, 882)
        self.assertEqual(max(PAIRS), LAST + 1)
        preview = verified(read(records(LAST + 1)[0]), LAST + 1)
        for side, value in (("plus", 82797328), ("minus", 82801694)):
            self.assertEqual(preview[side]["history_upper"], value)
            self.assertNotIn("after", preview[side])
        for step in range(END + 1, LAST + 1):
            self.assertEqual(records(step)[2], head)
            current, latest = chain_to(step)
            self.assertEqual(current[step]["prior"], head)
            head = latest
        prior = read(records(LAST)[0])
        checked = verified(prior, LAST)
        for side, row in current[LAST]["sides"].items():
            self.assertEqual(row["transport"], checked[side])
            self.assertLess(row["after"]["upper"], 10**8)
            self.assertLess(row["factor_ppb"], 10**9)
        self.assertEqual(records(LAST + 1)[2], head)
        with self.assertRaises(ValueError):
            records(LAST + 2)
        with self.assertRaises(ValueError):
            chain_to(LAST + 1)

    def test_incoming_bound_is_a_separate_step(self):
        path, _, prior, _, _ = records(END + 1)
        self.assertEqual(prior, chain_to(END)[1])
        transport = read(path)
        feedback = verified(transport, END + 1)
        for side in ("plus", "minus"):
            self.assertGreater(feedback[side]["history_upper"], 0)
            self.assertLess(
                feedback[side]["history_upper"],
                transport["sides"][side]["history_upper"],
            )
            diag = read(HERE / f"preflight-{END + 1}-{side}.json")
            self.assertLess(diag["signed_upper_ppb"], 10**9)
            self.assertGreater(diag["matrix_lower_ppb"], 10**9)

    def test_raw_intervals(self):
        s = read(HERE / "slip.json")
        self.assertEqual(s["last"], END)
        self.assertIn(864, s["sides"]["minus"]["p8"]["exceeds"]["field"])
        for paths in s["sides"].values():
            self.assertEqual(set(paths), {"p8", "4", "5", "6"})
            for path in paths.values():
                rows = path["endpoints"]
                self.assertEqual([r["step"] for r in rows], list(range(858, END + 1)))
                for row in rows:
                    for metric, key in (
                        ("field", "squares"),
                        ("signed", "signed_squares"),
                    ):
                        self.assertEqual(interval(*row[key]), row[metric])
                        if row["step"] >= FIRST:
                            self.assertEqual(row[metric]["status"], "below")
        saved = s["sides"]["minus"]["p8"]["endpoints"][868 - 858]
        self.assertEqual(saved["coarse"]["signed"]["status"], "unresolved")
        self.assertLess(saved["signed"]["upper_ppb"], 1000000)
