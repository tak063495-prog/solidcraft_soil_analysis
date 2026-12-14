"""A newer attempt must not alter the cost of a retained full-width state."""

import copy
import hashlib
import json
import unittest

from audit_level import HERE, sha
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
    def test_gmres_limit_is_failed_work_and_never_a_completed_correction(self):
        audit, events = prefix()
        before = trace(encode(events), audit)
        block = sample("limit", 1)
        block[2]["linear_solve"].update(dimension=32200, stored_nonzeros=1580516)
        block[-1].update(
            reason="GMRES iteration limit 3000; true residual=7.49e-10",
            newton_iteration=None,
            relative_force_residual=None,
        )
        for step in block:
            step.update(stage=STAGES[0], schema="soil-fem-stage-progress/1")
            events.append({**events[0], "sequence": len(events) + 1, "progress": step})
        raw = encode(events)
        after = trace(raw + b'{"partial":', audit, next_rejection=True)
        self.assertEqual(before, trace(raw, audit))
        self.assertEqual(
            before["progress_prefix_sha256"], after["checkpoint_prefix_sha256"]
        )
        self.assertEqual(
            after["rejection_prefix_sha256"], hashlib.sha256(raw).hexdigest()
        )
        self.assertEqual(after["rejection"]["outcome"], "gmres_limit")
        self.assertEqual(after["completed_linear"]["iterations"], 250)
        self.assertEqual(
            after["linear_failures"]["iterations_including_completed"], 3250
        )
        self.assertIsNone(after["linear_failures"]["elapsed_seconds"])
        state = audit["full"]
        state["source"] = {
            "generation": "stopped",
            "progress_sha256": after["rejection_prefix_sha256"],
        }
        state["rejected"] = [[0.25, 1.0]]
        terminal = trace(raw, audit)
        self.assertEqual(terminal["total"]["iterations"], 524)
        self.assertEqual(
            terminal["linear_failures"]["iterations_including_completed"], 3524
        )
        self.assertLessEqual(terminal["max_linear_residual"], 1e-10)
        self.assertGreater(
            terminal["linear_failures"]["max_true_relative_residual"], 1e-10
        )

    def test_rejection_requires_recorded_iteration_limit_and_excess_residual(self):
        for reason in (
            "GMRES iteration limit 2999; true residual=1e-9",
            "GMRES iteration limit 3000; true residual=1e-10",
            "GMRES iteration limit 3000; true residual=NaN",
            "GMRES iteration limit 3000; true residual=9e999",
            "GMRES iteration limit 3000; true residual=2e-9 more",
        ):
            block = sample("limit", 0)
            block[-1].update(
                reason=reason, newton_iteration=None, relative_force_residual=None
            )
            with self.subTest(reason=reason), self.assertRaises(ValueError):
                attempt(block, 0.5, full=True)
        block[-1]["reason"] = "GMRES iteration limit 3000; true residual=2e-9"
        with self.assertRaises(ValueError):
            attempt(block, 0.5)
        block[-1]["kind"] = "accepted"
        with self.assertRaises(ValueError):
            attempt(block, 0.5, full=True)

    def test_first_full_gravity_rejection_has_its_own_prefix(self):
        report = read(HERE / "fine-full-8.rejection.json")
        cost = HERE / "fine-full-8.cost.json"
        self.assertEqual(report["cost_sha256"], sha(cost))
        self.assertEqual(
            report["checkpoint_prefix_sha256"], read(cost)["progress_prefix_sha256"]
        )
        self.assertEqual(report["last_sequence"], 1174)
        row = report["rejection"]
        self.assertEqual((row["start"], row["target"]), (127 / 128, 1))
        self.assertEqual(row["failed_linear_solve"]["newton_iteration"], 15)
        self.assertEqual(report["completed_linear"]["iterations"], 8971)
        self.assertEqual(
            report["linear_failures"]["iterations_including_completed"], 11971
        )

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
