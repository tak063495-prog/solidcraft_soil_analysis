import copy
import unittest

from aitken import BEFORE, PINS, manifest, trial
from aitken_audit import EVIDENCE, sift, summary
from compare import events, load
from experiment import replay
from growth import STAGES
from parent_probe import TRIAL, expected


class AitkenTests(unittest.TestCase):
    def test_only_probe_and_newton_loop_changed(self):
        files = expected()
        changes = manifest()
        self.assertEqual(set(changes), set(files))
        self.assertEqual({k for k in files if files[k] != changes[k]}, {TRIAL, STAGES})
        self.assertEqual(replay.sha(BEFORE), PINS["raw"])
        self.assertIn(b'assert_eq!(mode, "h7");', trial())

    def test_original_increment_converged_without_repartition(self):
        data = summary(EVIDENCE)
        self.assertEqual(data, load(EVIDENCE / "summary.json"))
        self.assertEqual(data["original"]["newton"], 35)
        self.assertFalse(data["original"]["accepted"])
        self.assertTrue(data["trial"]["accepted"])
        self.assertEqual(data["trial"]["newton"], 22)
        self.assertEqual(data["trial"]["gmres_iterations"], 10007)
        self.assertEqual(data["maximum_partitions"], 1)
        self.assertEqual(data["first_adoption"], 5)
        self.assertEqual((data["proposals"], data["adoptions"]), (10, 10))

    def test_reject_bad_history_and_invented_improvement(self):
        rows = events(EVIDENCE / "h7.jsonl")
        index = next(i for i, v in enumerate(rows) if v["kind"] == "aitken")
        for field, bad in {
            "iteration": 2,
            "q": 0,
            "p": 1e30,
            "alignment": -1,
            "product": 0,
            "delta2": 0,
            "factor": 9,
            "previous_weight": 2,
            "scale": 0,
            "allowed": False,
            "adopt": False,
            "candidate_norm": 0,
        }.items():
            with self.subTest(field=field):
                changed = copy.deepcopy(rows)
                changed[index][field] = bad
                with self.assertRaises(ValueError):
                    sift(changed)
        rows[index - 1], rows[index] = rows[index], rows[index - 1]
        with self.assertRaises(ValueError):
            sift(rows)
