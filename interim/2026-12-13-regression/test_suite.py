"""Reject stale discovery, missing execution and impossible clean summaries."""

import unittest
from suite import check_python, check_rust, rust


class Shards(unittest.TestCase):
    def test_python(self):
        groups = {"python-core-0": ["A", "B"], "python-core-1": ["C"]}
        row = dict(
            group="python-core-0",
            all_discovered_tests_partitioned_exactly_once=True,
            all_group_test_ids=groups,
            discovered_test_ids=["A", "B", "C"],
            discovered_total=3,
            tests_run=2,
            assigned_total=2,
            test_elapsed_seconds={"A": 0.1, "B": 0.2},
            failures=0,
            errors=0,
            skipped=0,
            expected_failures=0,
            unexpected_successes=0,
        )
        log = "Ran 2 tests in 0.31s\n\nOK\n"
        self.assertEqual(check_python(row, log, groups), 2)
        for change in (
            dict(test_elapsed_seconds={"B": 0.2, "C": 0.1}),
            dict(skipped=1),
            dict(unexpected_successes=1),
            dict(discovered_test_ids=["A", "B", "B"]),
            dict(assigned_total=3),
            dict(tests_run=1),
            dict(all_group_test_ids={}),
            dict(test_elapsed_seconds={"A": 0.1, "B": float("nan")}),
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                check_python(row | change, log, groups)
        for bad in (log + "FAILED", log.replace("2 tests", "1 test")):
            with self.assertRaises(ValueError):
                check_python(row, bad, groups)

    def test_rust(self):
        key = "rust-integration-0"
        groups = {key: ["one"], "rust-integration-1": ["two"]}
        result = dict(
            result="ok", passed=5, failed=0, ignored=0, measured=0, filtered_out=0
        )
        row = dict(
            group=key,
            integration_target_shards=groups,
            integration_targets_total=2,
            commands=rust.commands(key, groups),
            test_results=[result],
        )
        log = "     Running tests/one.rs (target/release/deps/one-abc)\ntest result: ok. 5 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 3s\n"
        self.assertEqual(check_rust(row, log, groups), 5)
        self.assertEqual(check_rust(row, log.replace("tests/", "tests\\"), groups), 5)
        for bad in (
            log + log,
            log.replace("one.rs", "two.rs"),
            log.replace("0 ignored", "1 ignored"),
            log.replace("5 passed", "4 passed"),
            log + "test result: FAILED.\n",
        ):
            with self.assertRaises(ValueError):
                check_rust(row, bad, groups)
        for change in (
            dict(test_results=[]),
            dict(commands=[]),
            dict(test_results=[result | dict(ignored=1)]),
            dict(integration_targets_total=1),
        ):
            with self.assertRaises(ValueError):
                check_rust(row | change, log, groups)
