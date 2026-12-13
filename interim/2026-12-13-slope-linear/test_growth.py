import copy
import unittest
from pathlib import Path

from compare import events, load
from growth import (
    BEGIN,
    END,
    EVIDENCE,
    MARK,
    PINS,
    PLAN,
    STAGES,
    TRIAL,
    injected,
    manifest,
    records,
)
from growth_audit import check_schedule, control, summary, trace
from parent_probe import FOLDER, expected
from span_audit import attempts
from span_fields import fields


class GrowthTests(unittest.TestCase):
    def check_recorded(self, key, corrections, gmres, changes):
        path = EVIDENCE / key
        result = load(path / "summary.json")
        endpoint = result.pop("endpoint")
        self.assertEqual(summary(path, key), result)
        self.assertTrue(result["outcome"]["matched"])
        trial = result["trial"]
        self.assertEqual([r["corrections"] for r in trial["attempts"]], corrections)
        self.assertEqual(trial["completed_gmres_iterations"], gmres)
        returns = endpoint["last_return"]
        self.assertEqual(returns["count"], 129600)
        self.assertEqual(returns["mismatches"], changes)
        self.assertEqual(sum(returns["changes"].values()), changes)
        self.assertEqual(
            returns["control"],
            {"compression_edge": 26172, "shear_face": 19040, "elastic": 84388},
        )
        self.assertEqual(len(endpoint["fields"]), 9)
        for name, f in endpoint["fields"].items():
            if "load_kn" in name:
                self.assertEqual(f["difference_norm"], 0)
            self.assertLessEqual(f["max_absolute"], f["difference_norm"])
        return endpoint

    def test_twice(self):
        endpoint = self.check_recorded("x2", [9, 9, 8, 7], 18886, 15)
        self.assertAlmostEqual(
            endpoint["fields"]["displacement_m"]["relative_norm"],
            9.2221915e-7,
            delta=1e-14,
        )

    def test_fourfold(self):
        endpoint = self.check_recorded("x4", [9, 9], 10496, 36)
        self.assertAlmostEqual(
            endpoint["fields"]["displacement_m"]["relative_norm"],
            2.76530305e-6,
            delta=1e-14,
        )

    def test_eightfold(self):
        endpoint = self.check_recorded("x8", [25], 19829, 99)
        self.assertAlmostEqual(
            endpoint["fields"]["displacement_m"]["relative_norm"],
            7.04757595e-6,
            delta=1e-14,
        )
        rows = [r for r in events(EVIDENCE / "x8/x8.jsonl") if r["kind"] == "newton"]
        self.assertEqual(
            [
                r["newton_iteration"]
                for r in rows
                if r["relative_force_residual"] == rows[0]["relative_force_residual"]
            ],
            [0, 2, 5, 9, 14],
        )
        self.assertEqual(max(r["maximum_material_partitions"] for r in rows), 14)

    def test_reference(self):
        job, _, first, last = records()
        report = control()
        self.assertEqual(job["binding"]["checkpoint_interval"], 8)
        self.assertEqual([first["generation"], last["generation"]], [15, 16])
        self.assertEqual(report["accepted"], 8)
        self.assertEqual(report["progress"], END)
        self.assertEqual(report["attempts"][0]["from"], BEGIN)
        self.assertEqual(report["completed_gmres_iterations"], 34910)
        self.assertEqual(report["corrections"], 61)

    def test_probe_in_isolation(self):
        base = expected()
        self.assertEqual(
            {k for k, v in manifest().items() if v != base[k]}, {STAGES, TRIAL}
        )
        raw = injected(b"before" + MARK + b"after")
        self.assertIn(b"report.next_increment *= trial::factor()", raw)
        self.assertEqual(raw.count(MARK), 1)
        for other in (b"", raw, MARK * 2):
            with self.assertRaisesRegex(ValueError, "loop"):
                injected(other)

    def test_control_cannot_be_relabelled(self):
        rows = [t["progress"] for t in events(EVIDENCE / "live.jsonl")]
        seq = list(attempts(rows))
        with self.assertRaisesRegex(ValueError, "unfinished span"):
            check_schedule(seq[0], 1)
        with self.assertRaisesRegex(ValueError, "different step"):
            check_schedule(seq[0], 8)
        with self.assertRaisesRegex(ValueError, "extra trial"):
            check_schedule(rows, 2)
        with self.assertRaisesRegex(ValueError, "different endpoint"):
            fields(Path("missing"), {"matched": True, "progress": BEGIN}, end=END)

    @staticmethod
    def synthetic():
        # Synthetic schedule for validation only. Do not write a trial record.
        _, _, first, last = records()
        build = {"files": manifest(), "binary": "f" * 64, "plan": PLAN, "pins": PINS}
        src = {
            "kind": "source",
            "factor": 8,
            "result": first["checkpoint_sha256"],
            "parent": "a" * 64,
            "binary": build["binary"],
            "settings": load(FOLDER / "case.json")["settings"],
        }
        group = next(attempts([t["progress"] for t in events(EVIDENCE / "live.jsonl")]))
        for event in group:
            event["progress"] = END
        outcome = {
            "kind": "growth_outcome",
            "target_sha256": last["checkpoint_sha256"],
            "matched": True,
            "progress": END,
            "accepted": 1,
            "attempts": 1,
            "state": "b" * 64,
            "control": "c" * 64,
            "reason": "checkpoint_requested",
        }
        return build, [src, *group, outcome]

    def test_wrong_case_or_endpoint(self):
        build, series = self.synthetic()
        self.assertTrue(trace(build, "x8", series)["outcome"]["matched"])
        for i, k, v in [
            (0, "factor", 2),
            (0, "binary", "1" * 64),
            (0, "settings", {}),
            (-1, "target_sha256", "x"),
            (-1, "progress", BEGIN),
            (-1, "accepted", 0),
            (-1, "attempts", 2),
            (-1, "matched", False),
        ]:
            other = copy.deepcopy(series)
            other[i][k] = v
            with self.subTest(k=k), self.assertRaises(ValueError):
                trace(build, "x8", other)
        with self.assertRaises(ValueError):
            trace(build, "x2", series)

    def test_rejection_must_leave_initial_state_unchanged(self):
        build, rows = self.synthetic()
        rows[-3]["relative_force_residual"] = 1e-3
        rows[-2].update(
            kind="rejected", reason="not converged", relative_force_residual=1e-3
        )
        rows[-1].update(
            matched=False, reason="growth_trial_rejected", progress=BEGIN, accepted=0
        )
        with self.assertRaisesRegex(ValueError, "outcome"):
            trace(build, "x8", rows)
        rows[-1]["state"] = rows[0]["parent"]
        self.assertFalse(trace(build, "x8", rows)["outcome"]["matched"])


if __name__ == "__main__":
    unittest.main()
