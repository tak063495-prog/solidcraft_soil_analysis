import copy
import gzip
import json
import unittest

from passage import OUT, assess, baseline, load, record, replay_prefix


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
