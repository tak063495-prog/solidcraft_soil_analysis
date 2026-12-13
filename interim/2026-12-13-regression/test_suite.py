"""Reject stale discovery, missing execution and impossible clean summaries."""

import json
import unittest
from pathlib import Path

from suite import check_python, check_rust, rust


class Shards(unittest.TestCase):
    def test_boundary_release_receipt(self):
        here = Path(__file__).resolve().parent
        receipt = json.loads((here / "boundary-receipt.json").read_bytes())
        wet = here.parent / "2026-12-13-c01-substeps" / "production-wet.json"
        self.assertEqual(
            receipt["source_revision"], "7378b76ab8e57f7ad66fa907758fdbf560bb8712"
        )
        self.assertEqual(
            receipt["release_sha256"], json.loads(wet.read_bytes())["solver_sha256"]
        )
        self.assertEqual(receipt["integration_targets"], 76)
        expected = {
            "rust-core": 103,
            "rust-integration-0": 249,
            "rust-integration-1": 217,
            "python-core-0": 561,
            "python-core-1": 583,
            "python-mean-evidence": 4,
            "python-spatial-evidence": 4,
            "python-c01-switch": 4,
            "python-c01-path": 5,
            "python-c01-cause": 8,
        }
        self.assertEqual(
            {k: row["passed"] for k, row in receipt["groups"].items()}, expected
        )
        for row in receipt["groups"].values():
            for key in ("log_sha256", "inventory_sha256"):
                self.assertRegex(row[key], "^[0-9a-f]{64}$")
        for language in ("rust", "python"):
            self.assertEqual(
                receipt["passed"][language],
                sum(
                    n for name, n in expected.items() if name.startswith(language + "-")
                ),
            )
        self.assertEqual(sum(receipt["passed"].values()), 1738)

    def test_aitken_release_receipt(self):
        here = Path(__file__).resolve().parent
        old = json.loads((here / "ilut-receipt.json").read_bytes())
        receipt = json.loads((here / "aitken-receipt.json").read_bytes())
        self.assertEqual(
            receipt["source_revision"], "0071e5652b3f739f396ddd947fb0fd755933d91c"
        )
        self.assertEqual(
            receipt["release_sha256"],
            "f9a1501170f9a0ff1e0b9c8771a73c33fa9507da6125ee687d639fa7f471cc42",
        )
        self.assertEqual(receipt["integration_targets"], 75)
        self.assertEqual(receipt["groups"].keys(), old["groups"].keys())
        for name, row in receipt["groups"].items():
            added = 2 if name in ("rust-core", "rust-integration-1") else 0
            self.assertEqual(row["passed"], old["groups"][name]["passed"] + added)
            for key in ("log_sha256", "inventory_sha256"):
                self.assertRegex(row[key], "^[0-9a-f]{64}$")
        self.assertEqual(receipt["passed"], {"rust": 564, "python": 1165})
        self.assertEqual(sum(v["passed"] for v in receipt["groups"].values()), 1729)

    def test_ilut_release_receipt(self):
        here = Path(__file__).resolve().parent
        receipt = json.loads((here / "ilut-receipt.json").read_bytes())
        old = json.loads((here / "final-receipt.json").read_bytes())
        self.assertEqual(
            receipt["source_revision"], "89a49e89a6e9fa8c076417dc1112470513eb289a"
        )
        self.assertEqual(
            receipt["release_sha256"],
            "b7495e4e288cb92b08b04f0d4af9729645d74ef5d56fc53f21bac7114a1572bb",
        )
        self.assertNotEqual(receipt["release_sha256"], old["release_sha256"])
        self.assertEqual(receipt["integration_targets"], 75)
        self.assertEqual(receipt["groups"].keys(), old["groups"].keys())
        for k, row in receipt["groups"].items():
            added = {"rust-core": 2, "python-core-1": 6}.get(k, 0)
            self.assertEqual(row["passed"], old["groups"][k]["passed"] + added)
            for name in ("log_sha256", "inventory_sha256"):
                self.assertRegex(row[name], "^[0-9a-f]{64}$")
        self.assertEqual(receipt["passed"], {"rust": 560, "python": 1165})
        self.assertEqual(sum(v["passed"] for v in receipt["groups"].values()), 1725)

    def test_all_groups_and_case_replays_share_the_release_solver(self):
        here = Path(__file__).resolve().parent
        kernel = here.with_name("2026-12-13-joint-kernel")
        receipt = json.loads((here / "final-receipt.json").read_bytes())
        self.assertEqual(
            receipt["source_revision"], "5bd066b4c1a6de8ee1740ace48f0109e133c38f7"
        )
        self.assertEqual(receipt["integration_targets"], 75)
        groups = receipt["groups"]
        self.assertEqual(
            {key: row["passed"] for key, row in groups.items()},
            {
                "rust-core": 97,
                "rust-integration-0": 215,
                "rust-integration-1": 246,
                "python-core-0": 561,
                "python-core-1": 573,
                "python-mean-evidence": 4,
                "python-spatial-evidence": 4,
                "python-c01-switch": 4,
                "python-c01-path": 5,
                "python-c01-cause": 8,
            },
        )
        for lang in ("rust", "python"):
            self.assertEqual(
                receipt["passed"][lang],
                sum(v["passed"] for k, v in groups.items() if k.startswith(lang + "-")),
            )
        replays = json.loads((kernel / "final-production.json").read_bytes())
        endpoints = json.loads((kernel / "final-endpoints.json").read_bytes())
        self.assertEqual(sum(map(len, replays["groups"].values())), 43)
        self.assertEqual(len(endpoints["cases"]), 4)
        self.assertEqual(receipt["release_sha256"], replays["solver_sha256"])
        self.assertEqual(receipt["release_sha256"], endpoints["binary_sha256"])

    def test_python(self):
        groups = {"python-core-0": ["A", "B"], "python-core-1": ["C"]}
        row = {
            "group": "python-core-0",
            "all_discovered_tests_partitioned_exactly_once": True,
            "all_group_test_ids": groups,
            "discovered_test_ids": ["A", "B", "C"],
            "discovered_total": 3,
            "tests_run": 2,
            "assigned_total": 2,
            "test_elapsed_seconds": {"A": 0.1, "B": 0.2},
            "failures": 0,
            "errors": 0,
            "skipped": 0,
            "expected_failures": 0,
            "unexpected_successes": 0,
        }
        log = "Ran 2 tests in 0.31s\n\nOK\n"
        self.assertEqual(check_python(row, log, groups), 2)
        for change in (
            {"test_elapsed_seconds": {"B": 0.2, "C": 0.1}},
            {"skipped": 1},
            {"unexpected_successes": 1},
            {"discovered_test_ids": ["A", "B", "B"]},
            {"assigned_total": 3},
            {"tests_run": 1},
            {"all_group_test_ids": {}},
            {"test_elapsed_seconds": {"A": 0.1, "B": float("nan")}},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                check_python(row | change, log, groups)
        for bad in (log + "FAILED", log.replace("2 tests", "1 test")):
            with self.assertRaises(ValueError):
                check_python(row, bad, groups)

    def test_rust(self):
        key = "rust-integration-0"
        groups = {key: ["one"], "rust-integration-1": ["two"]}
        result = {
            "result": "ok",
            "passed": 5,
            "failed": 0,
            "ignored": 0,
            "measured": 0,
            "filtered_out": 0,
        }
        row = {
            "group": key,
            "integration_target_shards": groups,
            "integration_targets_total": 2,
            "commands": rust.commands(key, groups),
            "test_results": [result],
        }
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
            {"test_results": []},
            {"commands": []},
            {"test_results": [result | {"ignored": 1}]},
            {"integration_targets_total": 1},
        ):
            with self.assertRaises(ValueError):
                check_rust(row | change, log, groups)
