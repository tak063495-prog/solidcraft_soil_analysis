"""Regressions for the two prospectively recorded C-01 trajectories."""

import gzip
import hashlib
import json
import unittest
from collections import Counter
from copy import deepcopy

from paths import BASE, GROUND, HERE, MESH, P7, ROUTES, load, make, sha
from proposal import would_shorten
from score import SLIP, WORK, score

DATA = HERE / "evidence"


def read(name):
    rows = gzip.decompress((DATA / (name + ".jsonl.gz")).read_bytes())
    return [json.loads(line) for line in rows.splitlines()]


class Prospective(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = load(DATA / "summary.json")
        cls.records = {k: read(k) for k in ROUTES}

    def test_inputs_and_identical_control(self):
        inputs = self.report["inputs"]
        self.assertEqual(inputs["ground"], sha(GROUND))
        self.assertEqual(inputs["mesh"], sha(MESH))
        self.assertEqual(inputs["source"], sha(P7))
        self.assertNotEqual(self.report["observer"], self.report["solver"])
        self.assertEqual(set(self.report["routes"]), set(ROUTES))
        for name, row in self.report["routes"].items():
            case, _ = make(name)
            self.assertEqual(case["stages"][1]["initial_increment"], BASE)
            digest = hashlib.sha256(
                (json.dumps(case, indent=2) + "\n").encode()
            ).hexdigest()
            self.assertEqual(digest, inputs["files"][name]["case.json"])
            self.assertTrue(row["complete"])
            self.assertIsNone(row["failure"])
            self.assertEqual(row["record_sha256"], sha(DATA / (name + ".jsonl.gz")))
            self.assertNotEqual(row["control_sha256"], row["observed_sha256"])
            self.assertEqual(len(row["stable_sha256"]), 64)
            self.assertEqual(row["stable_sha256"], row["control_stable_sha256"])
            self.assertEqual(
                [f["name"] for f in row["frames"]],
                ["initial_equilibrated", "prime", "probe"],
            )
            self.assertEqual(
                row["frames"][-1]["contact"],
                {"open" if name == "opening" else "slip": 32},
            )
            for frame in row["frames"]:
                self.assertEqual(frame["maximum_equivalent_plastic_strain"], 0)
                self.assertLess(frame["relative_force_residual"], 1e-8)

    def test_entire_record_and_counts(self):
        for name, entries in self.records.items():
            with self.subTest(name=name):
                row = self.report["routes"][name]
                for key, value in score(entries, True).items():
                    self.assertEqual(row[key], value)
                c = row["counts"]
                self.assertEqual(row["last_accepted"], 1.0)
                self.assertEqual(len(entries), c["accepted"] + c["rejected"])
                self.assertEqual(c["forecast"], c["hit"] + c["clear"])
                self.assertEqual(c["forecast"], c["same_point_set"])
                self.assertEqual(c["forecast"], c["same_event_index_or_absent"])
                self.assertEqual(c["forecast"], c["paired"])
                self.assertEqual(c["equilibrated"], len(entries))
                self.assertFalse(row["point_disagreements"])
                self.assertEqual(
                    c["rejected"], c["hit"] + c.get("abstained_rejected", 0)
                )
                self.assertEqual(
                    c["accepted"], c["clear"] + c.get("abstained_accepted", 0)
                )
                self.assertLess(row["max_differences"]["event_progress"], BASE / 64)
                self.assertLessEqual(len(entries), 2065)
                self.assertLessEqual(row["prime_attempts"], 2065)
                self.assertEqual(
                    (
                        row["prime_attempts"],
                        len(entries),
                        c["forecast"],
                        c["hit"],
                        c["clear"],
                        c["matching_events"],
                    ),
                    {
                        "oblique": (45, 1251, 1251, 71, 1180, 41),
                        "opening": (93, 1776, 1249, 58, 1191, 40),
                    }[name],
                )

    def test_halving_only_charges_the_original_candidates(self):
        plan = load(DATA / "proposal.json")
        self.assertTrue(plan["experiment"]["shorten"])
        self.assertEqual(plan["baseline"], sha(DATA / "summary.json"))
        for name, entries in self.records.items():
            row = plan["routes"][name]
            minimum = make(name)[0]["settings"]["minimum_increment"]
            indices = [
                i for i, (p, t) in enumerate(entries, 1) if would_shorten(p, minimum)
            ]
            self.assertEqual(indices, row["halved_ids"])
            self.assertEqual(len(indices), 30 if name == "oblique" else 18)
            self.assertEqual(row["charged_proposals"], len(entries))
            self.assertEqual(row["original_attempts"], len(entries))
            self.assertEqual(row["solved_attempts"] + len(indices), len(entries))
            self.assertEqual(row["solved_attempts"], row["accepted"] + row["rejected"])
            self.assertEqual(
                row["accepted"], self.report["routes"][name]["counts"]["accepted"]
            )
            self.assertEqual(row["trimmed_control_sha256"], row["stable_sha256"])
            for i in indices:
                p, t = entries[i - 1]
                self.assertIsNone(p["forecast"]["friction_event"])
                self.assertIsNone(t["audit"]["friction_event_target"])
                self.assertFalse(t["accepted"])
                self.assertEqual(entries[i][0]["parent_sha256"], p["parent_sha256"])
                self.assertAlmostEqual(
                    entries[i][0]["to"],
                    p["from"] + (p["to"] - p["from"]) * 0.5,
                    places=15,
                )

    def test_preserve_unmet_endpoint_case(self):
        cases = load(DATA / "mechanics.json")
        for name, result in cases.items():
            self.assertEqual(
                result["control_sha256"], self.report["routes"][name]["control_sha256"]
            )
        self.assertFalse(cases["oblique"]["passed"])
        self.assertEqual(cases["oblique"]["requested"], 0.04)
        self.assertEqual(cases["oblique"]["actual"], -0.1 + (0.04 + 0.1))
        self.assertNotEqual(cases["oblique"]["actual"], 0.04)
        self.assertTrue(cases["opening"]["passed"])
        self.assertEqual(len(cases["opening"]["checked_frames"]), 3)
        self.assertLess(cases["opening"]["maximum_relative_force_residual"], 1e-8)

    def test_abstentions_are_not_hits(self):
        flags = Counter()
        for p, t in self.records["opening"]:
            if p["forecast"] is not None:
                continue
            a = t["audit"]
            self.assertIn("open", a["fine_status"])
            flags["open" in a["old_status"], t["accepted"]] += 1
        self.assertEqual(
            flags,
            {
                (True, True): 405,
                (True, False): 119,
                (False, True): 1,
                (False, False): 2,
            },
        )

    def test_perturbed_predicted_error_and_point(self):
        entries = deepcopy(self.records["oblique"][:2])
        entries[0][0]["forecast"]["slip_errors_m"][0][1] = SLIP * 2
        entries[1][0]["forecast"]["dissipation_errors_kpa_m"][7] = WORK * 2
        response = score(entries, False)
        self.assertEqual(response["counts"]["false_alarm"], 2)
        self.assertEqual(
            [r["predicted_ids"] for r in response["point_disagreements"]], [[0], [7]]
        )
        p, t = next(
            deepcopy(r)
            for r in self.records["oblique"]
            if r[0]["forecast"]["friction_event"]
        )
        index = self.records["oblique"].index([p, t])
        p["forecast"]["friction_event"][1] = (
            p["forecast"]["friction_event"][1] + 1
        ) % 32
        response = score([*self.records["oblique"][:index], [p, t]], False)
        self.assertEqual(len(response["point_disagreements"]), 1)

    def test_truncated_paths_and_changed_retries(self):
        entries = self.records["oblique"]
        with self.assertRaisesRegex(ValueError, "coverage"):
            score(entries[:2], True)
        i = next(i for i, (_, t) in enumerate(entries) if not t["accepted"])
        p, t = deepcopy(entries[i + 1])
        p["parent_sha256"] = "a" * 64
        with self.assertRaisesRegex(ValueError, "retry parent"):
            score([*entries[: i + 1], [p, t]], False)
        p, t = deepcopy(entries[i])
        t["committed_state_unchanged_on_rejection"] = False
        with self.assertRaisesRegex(ValueError, "rollback"):
            score([*entries[:i], [p, t]], False)

    def test_budget_change_nonfinite_and_reordered_proposals(self):
        original = self.records["oblique"][0]
        for key in ("slip_budget_m", "dissipation_budget_kpa_m"):
            p, t = deepcopy(original)
            p["forecast"][key] *= 2
            with self.assertRaisesRegex(ValueError, "budget"):
                score([[p, t]], False)
        p, t = deepcopy(original)
        t["audit"]["slip_errors_m"][0][0] = float("nan")
        with self.assertRaisesRegex(ValueError, "components"):
            score([[p, t]], False)
        with self.assertRaisesRegex(ValueError, "proposed path"):
            score(self.records["oblique"][1:3], False)


if __name__ == "__main__":
    unittest.main()
