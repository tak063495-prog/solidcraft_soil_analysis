"""A newer attempt must not alter the cost of a retained full-width state."""

import copy
import json
import unittest

from audit_level import HERE
from fine_cost import STAGES, attempt
from full_cost import trace
from secant_path import read
from test_fine_cost import sample


def prefix():
    d = read(HERE / "fine-full-1.json")
    events = []
    for i, target in enumerate(d["full"]["accepted"]):
        for step in sample("accepted", int(i == 0)):
            step.update(
                stage=STAGES[0], progress=target, schema="soil-fem-stage-progress/1"
            )
            if step["linear_solve"]:
                step["linear_solve"].update(
                    dimension=32200, stored_nonzeros=1580516, iterations=274
                )
            events.append(
                {
                    "schema": "soil-fem-stages-job-progress/1",
                    "sequence": len(events) + 1,
                    "job_id": d["job_id"],
                    "progress": step,
                }
            )
    return d, events


def encode(events):
    return b"".join(json.dumps(e).encode() + b"\n" for e in events)


class FullCostTests(unittest.TestCase):
    def test_two_rejections_are_counted_only_as_discarded_work(self):
        state = read(HERE / "fine-full-3.json")["full"]
        cost = read(HERE / "fine-full-3.cost.json")
        older = read(HERE / "fine-full-2.cost.json")
        self.assertEqual(cost["gravity"][:16], older["gravity"])
        self.assertEqual(state["accepted"][-3:], [85 / 128, 86 / 128, 87 / 128])
        self.assertEqual(
            state["rejected"], [[84 / 128, 88 / 128], [84 / 128, 86 / 128]]
        )
        failed = [r for r in cost["gravity"] if r["outcome"] != "accepted"]
        self.assertEqual(
            [(r["outcome"], r["solves"]) for r in failed],
            [("newton_limit", 35), ("line_search", 23)],
        )
        self.assertEqual(cost["accepted"]["solves"], state["accepted_newton"])
        self.assertEqual(cost["accepted"]["iterations"], state["accepted_gmres"])
        self.assertEqual(cost["rejected"]["solves"], 58)
        self.assertEqual(cost["total"]["iterations"], 61831)
        self.assertLessEqual(cost["max_linear_residual"], 1e-10)

    def test_first_two_retained_ledgers_share_a_prefix(self):
        old, new = [read(HERE / f"fine-full-{i}.cost.json") for i in (1, 2)]
        self.assertEqual(new["job_id"], old["job_id"])
        self.assertEqual(new["gravity"][:8], old["gravity"])
        self.assertEqual(new["gravity"][-1]["target"], 0.5)
        self.assertEqual(len(new["gravity"]), 16)
        self.assertEqual(new["total"]["solves"], 54)
        self.assertEqual(new["total"]["iterations"], 15721)
        self.assertLessEqual(new["max_linear_residual"], 1e-10)
        self.assertIsNone(new["hold"])

    def test_live_tail_is_outside_the_checkpoint(self):
        audit, events = prefix()
        raw = encode(events)
        saved = trace(raw, audit)
        self.assertEqual(saved, trace(raw + b'{"job_id":', audit))
        self.assertEqual(saved["total"], {"solves": 1, "iterations": 274, "seconds": 3})
        self.assertEqual(saved["rejected"]["iterations"], 0)
        self.assertEqual(len(saved["gravity"]), 8)
        self.assertIsNone(saved["hold"])
        with self.assertRaisesRegex(ValueError, "different checkpoint history"):
            trace(encode(events[:-1]), audit)

    def test_identity_and_solver_mismatch(self):
        audit, events = prefix()
        for key, value in (("sequence", 99), ("job_id", "foreign")):
            changed = copy.deepcopy(events)
            changed[1][key] = value
            with self.assertRaisesRegex(ValueError, "incorrect job"):
                trace(encode(changed), audit)
        for key, value in (
            ("dimension", 19320),
            ("stored_nonzeros", 861944),
            ("true_relative_residual", 1.01e-10),
        ):
            changed = copy.deepcopy(events)
            changed[2]["progress"]["linear_solve"][key] = value
            with self.assertRaisesRegex(ValueError, "wrong linear solve"):
                trace(encode(changed), audit)

    def test_full_width_filter_does_not_relax_half_width(self):
        block = sample("search")
        with self.assertRaisesRegex(ValueError, "wrong linear solve"):
            attempt(block, 0.5, full=True)
        for event in block:
            if event["linear_solve"]:
                event["linear_solve"].update(dimension=32200, stored_nonzeros=1580516)
        row, _ = attempt(block, 0.5, full=True)
        self.assertEqual(row["solves"], 2)
        self.assertEqual(row["outcome"], "line_search")
        with self.assertRaisesRegex(ValueError, "wrong linear solve"):
            attempt(block, 0.5)
