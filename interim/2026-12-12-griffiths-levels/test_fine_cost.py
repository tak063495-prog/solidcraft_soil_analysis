"""Check the rejected linear work and terminal accounting without local run files."""

import unittest

from fine_cost import END, OUT, attempt, read, sha


def sample(outcome, n=1):
    def event(kind, **kw):
        return {
            "kind": kind,
            "progress": 1,
            "stage_index": 0,
            "linear_solve": None,
        } | kw

    block = [event("attempt_started")]
    for k in range(n + 1):
        final = k == n and outcome == "accepted"
        r = 1e-11 if final else 0.25
        block.append(
            event(
                "newton",
                newton_iteration=k,
                maximum_material_partitions=1,
                relative_force_residual=r,
            )
        )
        if k < n or outcome == "search":
            block.append(
                event(
                    "linear_solved",
                    newton_iteration=k,
                    linear_solve={
                        "method": "csr_gmres_ilu0",
                        "dimension": 19320,
                        "stored_nonzeros": 861944,
                        "iterations": 250,
                        "true_relative_residual": 1e-11,
                        "elapsed_seconds": 3,
                    },
                )
            )
    if outcome == "accepted":
        block.append(
            event(
                "accepted",
                newton_iteration=n,
                relative_force_residual=r,
                reason="converged_material_force",
            )
        )
    else:
        reason = (
            "Newton iteration limit"
            if outcome == "limit"
            else f"global line search failed at iteration={n},"
        )
        block.append(event("rejected", reason=reason))
    return block


class FineCostTests(unittest.TestCase):
    def test_line_search_counts_discarded_correction(self):
        row, _ = attempt(sample("search"), 0.5)
        self.assertEqual(row["outcome"], "line_search")
        self.assertEqual(row["solves"], 2)
        self.assertEqual(row["iterations"], 500)
        row, _ = attempt(sample("limit", 35), 0.5)
        self.assertEqual(row["solves"], 35)
        with self.assertRaisesRegex(ValueError, "Newton limit"):
            attempt(sample("limit", 34), 0.5)

    def test_no_cost_for_hold_and_no_optimistic_residual(self):
        hold = sample("accepted", 0)
        for step in hold:
            step["stage_index"] = 1
        self.assertEqual(attempt(hold, 1)[0]["solves"], 0)
        block = sample("accepted")
        block[2]["linear_solve"]["true_relative_residual"] = 1.01e-10
        with self.assertRaisesRegex(ValueError, "linear solve"):
            attempt(block, 0.5)
        block = sample("accepted")
        block[-1]["relative_force_residual"] = 0
        with self.assertRaisesRegex(ValueError, "acceptance"):
            attempt(block, 0.5)
        block = sample("accepted")
        block[1]["progress"] = 0.75
        with self.assertRaisesRegex(ValueError, "mixed"):
            attempt(block, 0.5)

    def test_work_matches_retained_terminal_solution(self):
        data = read(OUT)
        self.assertEqual(data["audit_sha256"], sha(END))
        front = read(END)["front"]
        self.assertEqual(data["progress_sha256"], front["source"]["progress_sha256"])
        self.assertEqual(data["accepted"]["iterations"], front["accepted_gmres"])
        self.assertEqual(data["accepted"]["solves"], front["accepted_newton"])
        self.assertEqual(data["hold"]["solves"], 0)
        self.assertLessEqual(data["max_linear_residual"], 1e-10)
        rows = data["gravity"]
        self.assertEqual(
            [x["solves"] for x in rows if x["outcome"] != "accepted"], [23, 30, 35]
        )
        self.assertEqual([x["max_partitions"] for x in rows[-3:]], [644, 74, 72])
        for key in ("solves", "iterations", "seconds"):
            self.assertAlmostEqual(data["total"][key], sum(row[key] for row in rows))
            self.assertAlmostEqual(
                data["after_checkpoint_8"][key], sum(row[key] for row in rows[-3:])
            )
