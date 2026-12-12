import unittest
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import experiment as exp


class Observations(unittest.TestCase):
    def setUp(self):
        self.data = exp.read(exp.HERE / "timings.json")
        self.samples = self.data["measurements"]
        self.first = self.samples[0]["timings"][0]

    def reject(self, reason):
        with self.assertRaisesRegex(ValueError, reason):
            exp.verify(self.data)

    def test_retained(self):
        self.assertEqual(exp.verify(self.data)["trials"], 28800)
        self.assertEqual(sum(v["pairs"] for v in self.data["summary"]["timing"]), 216)

    def test_retained_endpoints(self):
        prior = exp.HERE.with_name("2026-12-13-stage-endpoints") / "comparison.json"
        old = exp.read(prior)["cases"]
        new = exp.read(exp.HERE / "endpoint-results.json")
        self.assertEqual(new["prior_sha256"], exp.sha(prior))
        self.assertEqual(set(new["cases"]), set(old))
        for case, v in new["cases"].items():
            self.assertEqual(v["stable_sha256"], old[case]["corrected_stable_sha256"])
            self.assertEqual(v["attempts"], old[case]["attempts"])
            self.assertEqual(v["audited_frames"], old[case]["audited_frames"])
        self.assertEqual(sum(v["attempts"] for v in new["cases"].values()), 3235)
        self.assertEqual(sum(v["audited_frames"] for v in new["cases"].values()), 18)

    def test_same_solver_for_complete_stage_replays(self):
        capture = exp.read(exp.HERE / "production.json")
        endpoint = exp.read(exp.HERE / "endpoint-results.json")
        baseline = exp.read(
            exp.HERE.with_name("2026-12-13-tri6-contact") / "production.json"
        )
        self.assertEqual(capture["solver_sha256"], endpoint["binary_sha256"])
        self.assertNotEqual(capture["solver_sha256"], baseline["solver_sha256"])
        self.assertEqual(
            {k: len(g) for k, g in capture["groups"].items()},
            {"series": 15, "water": 22, "mc": 6},
        )
        for group, values in capture["groups"].items():
            expected = baseline["groups"][group]
            self.assertEqual(expected.keys(), values.keys())
            for k, item in values.items():
                self.assertEqual(item["stable_sha256"], expected[k]["stable_sha256"])
                self.assertNotEqual(item["result_sha256"], expected[k]["result_sha256"])

    def test_release_matches_isolated_binary_in_both_replays(self):
        final = exp.read(exp.HERE / "final-production.json")
        endpoints = exp.read(exp.HERE / "final-endpoints.json")
        before = exp.read(exp.HERE / "production.json")
        old = exp.read(exp.HERE / "endpoint-results.json")
        self.assertEqual(final["solver_sha256"], endpoints["binary_sha256"])
        self.assertRegex(final["solver_sha256"], r"^[0-9a-f]{64}$")
        self.assertNotEqual(final["solver_sha256"], before["solver_sha256"])
        self.assertEqual(endpoints["prior_sha256"], old["prior_sha256"])
        self.assertEqual(final["groups"].keys(), before["groups"].keys())
        pairs = [(old["cases"], endpoints["cases"], "raw_sha256")]
        for group, cases in before["groups"].items():
            pairs.append((cases, final["groups"][group], "result_sha256"))
        for original, release, raw in pairs:
            self.assertEqual(original.keys(), release.keys())
            for name, sample in original.items():
                with self.subTest(case=name):
                    self.assertRegex(release[name][raw], r"^[0-9a-f]{64}$")
                    self.assertNotEqual(sample[raw], release[name][raw])
                    self.assertEqual(
                        {k: v for k, v in release[name].items() if k != raw},
                        {k: v for k, v in sample.items() if k != raw},
                    )

    def test_changed_digest_in_all_runs(self):
        for sample in self.samples:
            sample["checked"]["digest"] = "0" * 64
        self.reject("point tests")

    def test_lost_transition(self):
        self.samples[0]["checked"]["transitions"][1][2] = 0
        self.reject("coverage")

    def test_session_mismatch(self):
        self.samples[-1]["checked"]["trials"] -= 1
        self.reject("digest changed")

    def test_incomplete(self):
        self.samples.pop()
        self.reject("three sessions")

    def test_missing_case(self):
        self.samples[1]["timings"].pop()
        self.reject("missing measurement")

    def test_benchmark_count(self):
        self.first["iterations"] += 1
        self.reject("changed benchmark")

    def test_no_reference(self):
        self.first["paired_ns"][0][0] = 0
        self.reject("bad time")

    def test_missing_pair(self):
        self.first["paired_ns"].pop()
        self.reject("missing pair")

    def test_altered_statistic(self):
        self.data["summary"]["timing"][1]["median_ratio"] += 1
        self.reject("raw observations")

    def test_wrong_driver(self):
        self.data["driver_sha256"] = "1" * 64
        self.reject("wrong driver")

    def test_no_comparison(self):
        sources = self.data["source_sha256"]
        sources["src/joint_law.rs"] = sources["examples/previous/joint_law.rs"]
        self.reject("no update")


if __name__ == "__main__":
    unittest.main()
