import copy
import gzip
import json
import unittest

from passage import OUT, assess, baseline, load, record, replay_prefix
from paths import HERE, totals


class FirstPassageTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = gzip.decompress((OUT / "events.jsonl.gz").read_bytes())
        cls.rows, _ = replay_prefix(cls.raw)

    def test_receipt_matches_every_event_and_original_failure(self):
        data = record(self.raw)
        self.assertEqual(data, load(OUT / "comparison.json"))
        self.assertEqual(data["trace"]["events"], 691)
        self.assertEqual(data["same_decisions"], 19)
        self.assertEqual(data["common_schedule"], 32)
        self.assertEqual(len(data["accepted_to_parent"]), 27)
        self.assertEqual(
            (data["accepted_newton_before"], data["accepted_newton_after"]), (321, 247)
        )
        self.assertEqual(data["work_to_parent"]["rejected"], 5)
        self.assertEqual(
            data["work_to_target"]["total"] - data["work_to_parent"]["total"], 8807
        )
        trial = data["accepted_trial"]
        self.assertEqual((trial["from"], trial["to"]), (0.4716796875, 0.47265625))
        self.assertEqual(len(trial["linear"]), 18)
        self.assertTrue(all(v > 1e-8 for v in trial["force"][:-1]))
        self.assertLessEqual(trial["force"][-1], 1e-8)
        self.assertEqual(
            [r["target"] for r in data["old_rejections"]],
            [0.47265625, 0.47216796875, 0.471923828125],
        )

    def test_all_three_saved_sections_match_accepted_work(self):
        continuation = gzip.decompress((OUT / "to-generation-4.jsonl.gz").read_bytes())
        rows, trace = replay_prefix(self.raw + continuation)
        self.assertEqual(trace["events"], 809)
        self.assertEqual(
            trace["sha256"],
            "20819edaa28e1756c1bd727ce1633d02152f5f002b4f72316668c73044c65b4e",
        )
        points = totals(rows)
        saved = load(
            HERE.with_name("2026-12-13-slope-section") / "aitken" / "snapshots.json"
        )
        self.assertEqual(saved["job_id"], record(self.raw)["job"])
        self.assertEqual([s["generation"] for s in saved["snapshots"]], [2, 3, 4])
        for s in saved["snapshots"]:
            work = points[s["progress"]]
            self.assertEqual(work["accepted"], s["generation"] * 8)
            self.assertEqual(work["accepted"], s["accepted"])
            self.assertEqual(work["rejected"], s["rejected"])
            self.assertEqual(work["accepted_work"], s["accepted_linear_iterations"])
            accepted = [
                r for r in rows if r["tag"] == "ok" and r["to"] <= s["progress"]
            ]
            self.assertEqual(accepted[-1]["force"][-1], s["residual"])
            self.assertEqual(
                sum(len(r["linear"]) for r in accepted), s["accepted_newton"]
            )
        self.assertEqual([len(r["linear"]) for r in rows[33:]], [14, 12, 14, 13])
        self.assertEqual(rows[-1]["to"], 0.4765625)

    def test_rejects_unfinished_or_different_history(self):
        with self.assertRaisesRegex(ValueError, "end at acceptance"):
            replay_prefix(b"".join(self.raw.splitlines(keepends=True)[:-1]))
        with self.assertRaisesRegex(ValueError, "monitored prefix"):
            replay_prefix(b" " + self.raw)
        rows = copy.deepcopy(self.rows)
        rows[-1]["to"] = 0.471923828125
        with self.assertRaisesRegex(ValueError, "original failed increment"):
            assess(rows, baseline())
        rows = copy.deepcopy(self.rows)
        rows[20]["to"] -= 1 / 8192
        with self.assertRaisesRegex(ValueError, "schedule"):
            assess(rows, baseline())

    def test_rejects_relaxed_force_gate_even_if_newton_count_matches(self):
        lines = self.raw.splitlines(keepends=True)
        for i in (-2, -1):
            row = json.loads(lines[i])
            row["progress"]["relative_force_residual"] = 1.1e-8
            lines[i] = json.dumps(row).encode() + b"\n"
        with self.assertRaises(ValueError):
            record(b"".join(lines))
