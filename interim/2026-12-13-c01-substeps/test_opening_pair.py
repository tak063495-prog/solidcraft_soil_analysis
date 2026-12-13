import tempfile
import unittest
from pathlib import Path

import numpy as np
from opening_pair import (
    GRID,
    SPLIT,
    STAGES,
    compare,
    difference,
    evaluate,
    fields,
    prefix,
    read,
    sha,
)


class Series:
    def __init__(self):
        self.count = (SPLIT + 1) * GRID
        self.meta = {"fields": {"u": {}, "reaction": {}}}
        self.values = {key: np.zeros((self.count, 2)) for key in self.meta["fields"]}

    def grid(self, key, n):
        return self.values[key]


class NativePairTests(unittest.TestCase):
    def test_preserved_75_percent_results(self):
        root = Path(__file__).resolve().parent
        pair = read(root / "opening-pair-75.json")
        path = root / "opening-75.json"
        self.assertEqual(sha(path), pair["weighted_sha256"])
        baseline, weighted = pair["control"], read(path)
        self.assertEqual(compare(baseline, weighted), pair["comparison"])
        for report in (baseline, weighted):
            self.assertIs(report["passed"], True)
            self.assertEqual(report["meets_on_prefix"], 22)
            self.assertEqual(report["verdict"]["passed"], 154)
        for n in ("256", "512", "1024"):
            one = read(root / f"opening-pair-75-{n}.json")
            self.assertEqual(one["matches"][n], pair["matches"][n])
            self.assertIsNone(one["control"]["passed"])
            self.assertEqual(baseline["levels"][n], one["control"]["levels"][n])
        a, b = baseline["levels"]["1024"], weighted["levels"]["1024"]
        self.assertEqual(a["fields"], b["fields"])
        self.assertEqual(
            a["receipt"]["dissipation.jsonl"], b["receipt"]["dissipation.jsonl"]
        )
        self.assertEqual(b["attempts"] - a["attempts"], -3)
        for metric in ("coarse_norm", "fine_norm"):
            reaction = pair["comparison"]["reaction"]["recontact"]
            work = pair["comparison"]["plastic_dissipation"]["recontact"]
            self.assertLess(reaction[metric]["fractional_change"], -0.27)
            self.assertGreater(work[metric]["fractional_change"], 0)

    def test_earliest_change_across_all_fields(self):
        a, b = Series(), Series()
        b.values["u"][SPLIT * GRID + 16] = 2.0
        b.values["reaction"][SPLIT * GRID, 1] = 1.0
        match = fields(a, b)
        self.assertEqual(match["common_prefix"], 768)
        self.assertEqual(match["first_difference"], {"stage": "recontact", "sample": 1})
        a.values["u"][SPLIT * GRID - 1, 0] = 1.0
        with self.assertRaisesRegex(ValueError, "pre-recontact"):
            fields(a, b)

    def test_every_work_line_must_match_including_off_grid(self):
        stages = {"stages": [{"stage": stage, "accepted": 1} for stage in STAGES]}
        with tempfile.TemporaryDirectory() as tmp:
            dirs = [Path(tmp) / item for item in ("control", "weighted")]
            for folder in dirs:
                folder.mkdir()
                (folder / "dissipation.jsonl").write_bytes(b"one\ntwo\nthree\nlater\n")
            path = dirs[1] / "dissipation.jsonl"
            path.write_bytes(b"one\ntwo\nthree\nchanged\n")
            self.assertEqual(prefix(stages, stages, dirs)["accepted"], 3)
            for raw in (b"one\nchanged\nthree\n", b"one\ntwo\n", b"one\ntwo\nthree"):
                path.write_bytes(raw)
                with self.assertRaisesRegex(ValueError, "work before"):
                    prefix(stages, stages, dirs)

    def test_early_stop_overrides_unfinished_score(self):
        ok = {"within_cap": True, "complete": True}
        self.assertIsNone(evaluate({"256": ok}, [None])["passed"])
        for setting in ("within_cap", "complete"):
            fail = {**ok, setting: False}
            self.assertFalse(evaluate({"256": fail}, [None])["passed"])
        with self.assertRaisesRegex(ValueError, "order"):
            evaluate({"256": ok, "1024": ok, "512": ok}, [None] * 3)
        with self.assertRaisesRegex(ValueError, "count"):
            evaluate({"256": ok, "512": ok}, [None] * 2)

    def test_zero_reference_is_not_an_improvement(self):
        left = {"coarse_norm": 0.0, "fine_norm": 2.0, "cosine": None, "meets": False}
        right = {"coarse_norm": 2.0, "fine_norm": 1.0, "cosine": 1.0, "meets": True}
        change = difference(left, right)
        self.assertIsNone(change["coarse_norm"]["fractional_change"])
        self.assertEqual(change["fine_norm"]["fractional_change"], -0.5)
        self.assertEqual(change["passes"], [False, True])
