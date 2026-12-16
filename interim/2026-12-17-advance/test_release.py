"""Verify the contact chain and independent slope records for this release."""

import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "2026-12-16-extension"))
from publish_advance import (
    HERE,
    PREV,
    chain_to,
    check,
    check_plan,
    read,
    records,
    verified,
)
from publish_extension import PINS, archive_depth
from slip_report import gather
from slip_space import interval


class Results(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.slip = read(HERE / "slip.json")
        cls.last = cls.slip["last"]
        cls.chain, cls.head = chain_to(cls.last)

    def test_joint_record(self):
        rows, slope = check()
        self.assertEqual(len(rows), 2 * (self.last - 864))
        self.assertEqual(slope["elements"], 6400)
        self.assertLess(slope["rust"]["progress"], 1.0)
        self.assertAlmostEqual(
            max(row[3] for row in slope["history"]),
            slope["rust"]["relative_free_residual"],
            delta=1.0e-11,
        )

    def test_force_limits(self):
        for step in range(865, self.last + 1):
            proof = self.chain[step]
            self.assertEqual(proof["prior"], chain_to(step - 1)[1])
            for side in ("plus", "minus"):
                row = proof["sides"][side]
                a = row["after"]
                self.assertLess(a["upper"], 10**8)
                self.assertEqual(a["depth"], archive_depth(step))
                self.assertEqual(a["last"], a["depth"] + 5)
                self.assertEqual(row["transport"]["history_upper"], a["history_upper"])
                self.assertLess(row["factor_ppb"], 10**9)
                self.assertLessEqual(
                    row["change_upper"] + row["corrected_error_upper"], 10**9
                )
                self.assertEqual(len(row["correction"]), 600)
                for d in (9, a["depth"]):
                    self.assertEqual(len(bytes.fromhex(PINS[step, side, d])), 32)

    def test_868_incoming(self):
        step = self.last + 1
        self.assertEqual(chain_to(step)[0][step]["prior"], self.head)
        file, _, head, _, _ = records(step)
        self.assertEqual(head, self.head)
        estimate = verified(read(file), step)
        for side in ("plus", "minus"):
            self.assertLess(
                estimate[side]["history_upper"],
                read(file)["sides"][side]["history_upper"],
            )
            self.assertEqual(
                estimate[side], chain_to(step)[0][step]["sides"][side]["transport"]
            )

    def test_comparison(self):
        self.assertEqual(self.slip["chain"], self.head)
        self.assertIn(864, self.slip["sides"]["minus"]["p8"]["exceeds"]["field"])
        for paths in self.slip["sides"].values():
            self.assertEqual(set(paths), {"p8", "4", "5", "6"})
            for info in paths.values():
                rows = info["endpoints"]
                self.assertEqual(
                    [r["step"] for r in rows], list(range(858, self.last + 1))
                )
                for row in rows:
                    for key, raw in (
                        ("field", "squares"),
                        ("signed", "signed_squares"),
                    ):
                        self.assertEqual(interval(*row[raw]), row[key])
                        if row["step"] >= 865:
                            self.assertEqual(row[key]["status"], "below")

    def test_changed_interval_is_rejected(self):
        # Do not let a favourable 'below' status override the squared bounds.
        entry = self.slip["sides"]["plus"]["p8"]
        rows = [dict(entry["endpoints"][-1], step=j) for j in range(830, self.last + 1)]
        rows[0]["field"] = dict(rows[0]["field"], upper_ppb=0)
        group = {"steps": rows, "source": entry["source"]}
        with tempfile.TemporaryDirectory() as root:
            folder = Path(root)
            (folder / "certplus.json").write_text(
                json.dumps(dict.fromkeys(["p8", "4", "5", "6"], group)), encoding="utf8"
            )
            with self.assertRaisesRegex(ValueError, "different comparison bounds"):
                gather(folder, self.last, report_failures=True)

    def test_matching_load_path(self):
        prior = read(PREV / "slope.json")
        result = read(HERE / "slope.json")
        plan = read(HERE / "recipe.json")
        self.assertTrue(check_plan(prior, result, plan))
        result["history"][-2][0] = np.nextafter(result["history"][-2][0], 1.0)
        self.assertFalse(check_plan(prior, result, plan))
