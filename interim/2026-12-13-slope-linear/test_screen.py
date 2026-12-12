import unittest

from compare import events, load
from experiment import HERE
from screen import PLAN, TRIAL, expected_sources
from screen_audit import evaluate, verify_build


class ScreenTests(unittest.TestCase):
    def test_matrix_and_control(self):
        settings = [
            (v["drop_tolerance"], v["fill_limit"])
            for v in PLAN.values()
            if v is not None
        ]
        self.assertCountEqual(
            settings, [(d, n) for d in (1e-4, 1e-3) for n in (64, 200)]
        )
        for key in ("ilut", "ilu0"):
            trace = events(HERE / f"evidence/new-{key}.jsonl")
            self.assertTrue(evaluate(key, trace, trace[0]["binary"])["accepted"])
            trace[3]["linear_solve"]["iterations"] += 1
            with self.assertRaisesRegex(ValueError, "different control"):
                evaluate(key, trace, trace[0]["binary"])

    def test_no_unrelated_source_changes(self):
        previous = load(HERE / "evidence/new-build.json")
        previous["plan"] = list(PLAN)
        inputs = expected_sources()
        self.assertEqual(
            {k for k in inputs if inputs[k] != previous["files"][k]}, {TRIAL}
        )
        with self.assertRaisesRegex(ValueError, "different sources"):
            verify_build(previous)
        previous["files"] = inputs
        verify_build(previous)
        previous["plan"].pop()
        with self.assertRaisesRegex(ValueError, "different plan"):
            verify_build(previous)

    def test_no_relabelled_settings(self):
        trace = events(HERE / "evidence/new-ilut.jsonl")
        for key in ["drop3_64", "drop4_64", "drop3_200", "ilu0"]:
            with self.assertRaisesRegex(ValueError, "parent or options"):
                evaluate(key, trace, trace[0]["binary"])
