"""Genuine terminal point-351 stops are distinct from the missing point-272 starts."""

import copy
import json
import unittest
from unittest.mock import patch

from entry import HERE, records
from terminal_parents import TRIALS, identify, references, terminal
from terminal_trace import PARENTS, compare, local_inputs, verify_trace

RAW = HERE / "evidence/terminal-351"


class TerminalParents(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ledger = records()
        cls.stops = json.loads(PARENTS.read_bytes())
        cls.refs = references()
        cls.events = list(
            map(json.loads, (RAW / "trace.jsonl").read_bytes().splitlines())
        )

    def test_exact_inventory_and_trial_limit(self):
        with patch("subprocess.run", side_effect=AssertionError):
            inventory = identify(self.ledger)
        self.assertEqual(inventory, self.stops["inventory"])
        self.assertEqual(inventory["rejected"], {"272": 10, "351": 154})
        self.assertEqual(
            inventory["matched_rejections"], {"272": [], "351": [1997, 1998]}
        )
        self.assertEqual(inventory["accepted"], 430)
        self.assertEqual(self.stops["cumulative_global_trials"], 2000)
        self.assertEqual(self.stops["global_trials_added"], 0)

    def test_cross_path_and_unbound_width(self):
        for t in TRIALS:
            start, _ = self.ledger[t]
            terminal(t, start)
            for change in (
                {"width_m": start["width_m"] / 2},
                {"parent_hash": "0" * 64},
                {"path": "ordinary-named"},
                {"total": 2000},
            ):
                with self.subTest(t=t, change=change), self.assertRaises(ValueError):
                    terminal(t, start | change)
        with self.assertRaises(ValueError):
            terminal(1559, self.ledger[1559][0])

    def test_no_skipped_or_substituted_history(self):
        for change in ("gap", "hash", "reason", "load", "iteration"):
            ledger = copy.deepcopy(self.ledger)
            start, end = ledger[1997]
            if change == "gap":
                del ledger[1500]
            elif change == "hash":
                start["parent_hash"] = "0" * 64
            elif change == "reason":
                end["reason"] = end["reason"].replace("351", "272")
            elif change == "load":
                end["lambda_after"] += 1.0e-9
            else:
                end["iterations"].append({})
            with self.subTest(change=change), self.assertRaises(ValueError):
                identify(ledger)

    def test_offline_direction_and_all_candidate_checks(self):
        with patch("subprocess.run", side_effect=AssertionError):
            result = verify_trace(RAW, local_inputs())
        saved = json.loads((HERE / "evidence/terminal-trace.json").read_bytes())
        self.assertEqual(result, saved)
        self.assertEqual(
            result["trace"]["directions"], {"native_agree": 2, "refined_agree": 2}
        )
        for t in TRIALS:
            row = result["groups"][str(t)]
            self.assertLess(row["initial_multiplier_direction"], 0)
            self.assertEqual(row["negative_candidates"], 30)
            self.assertEqual(row["observer_candidate_norms"], 0)
            self.assertEqual(row["independent_norm_decreases"], 26)
            self.assertEqual(row["positive_pressure"], 23)
            self.assertEqual(row["comparisons"]["jacobian"]["components"], 64)
            self.assertEqual(
                row["comparisons"]["independent_candidate_norm"]["components"], 30
            )

    def test_a_candidate_cannot_be_relabelled_or_dropped(self):
        for change in (
            "accepted",
            "direction",
            "residual",
            "candidate",
            "observer",
            "drop",
        ):
            events = copy.deepcopy(self.events[:36])
            old = copy.deepcopy(self.refs[1997])
            if change == "accepted":
                events[5]["accepted"] = True
            elif change == "direction":
                events[4]["correction"][7] *= -1
            elif change == "residual":
                old[-1]["candidate_norm"] += 1e-6
            elif change == "candidate":
                events[20]["x"][7] = 0
            elif change == "observer":
                events[-2]["residual_norm"] = old[-1]["candidate_norm"]
            else:
                del events[20]
            with self.subTest(change=change), self.assertRaises(ValueError):
                compare(old, events)
