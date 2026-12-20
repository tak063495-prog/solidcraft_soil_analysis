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
from feedback_857 import verified
from slip_space import interval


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
        self.assertEqual(records(END + 1)[2], head)
        extended, latest = chain_to(END + 1)
        self.assertEqual(extended[END + 1]["prior"], head)
        self.assertEqual(records(END + 2)[2], latest)
        next_history, latest = chain_to(END + 2)
        self.assertEqual(next_history[END + 2]["prior"], chain_to(END + 1)[1])
        self.assertEqual(records(END + 3)[2], latest)
        current, head = chain_to(END + 3)
        self.assertEqual(current[END + 3]["prior"], latest)
        self.assertEqual(records(END + 4)[2], head)
        current, latest = chain_to(END + 4)
        self.assertEqual(current[END + 4]["prior"], head)
        self.assertEqual(records(END + 5)[2], latest)
        current, head = chain_to(END + 5)
        self.assertEqual(current[END + 5]["prior"], latest)
        self.assertEqual(records(END + 6)[2], head)
        verified, latest = chain_to(END + 6)
        self.assertEqual(verified[END + 6]["prior"], head)
        self.assertEqual(records(END + 7)[2], latest)
        with self.assertRaises(ValueError):
            records(END + 8)
        with self.assertRaises(ValueError):
            chain_to(END + 7)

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
