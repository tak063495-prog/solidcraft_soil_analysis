"""Check the additional C-01 trials without the large field archives."""

import unittest

from fixed_transfer import stage_verdict
from route_report import HASHES, HERE, PATHS, read, require, sha
from stage_table import render
from weighted_prefix import STAGES, common


def verified_pair(route):
    ref = HERE / PATHS[route][0]
    files = {
        name: HERE / f"weighted-{route}-{name}.json"
        for name in ("report", "comparison", "carry")
    }
    old = read(ref)
    trial = read(files["report"])
    comparison = read(files["comparison"])
    carry = read(files["carry"])
    require(
        all(doc["route"] == route for doc in (trial, comparison, carry))
        and trial["build"] == read(HERE / "weighted-step.json")["build"]
        and sha(ref)
        == HASHES[route]
        == trial["baseline_sha256"]
        == comparison["base_sha256"]
        == carry["base_sha256"]
        and sha(files["report"])
        == comparison["capped_sha256"]
        == carry["trial_sha256"],
        "different build or route",
    )
    require(
        (HERE / f"weighted-{route}.csv").read_bytes() == render(old, trial)
        and stage_verdict(trial) == trial["verdict"],
        "different stage comparison",
    )
    for key, report in (("original", old), ("capped", trial)):
        require(
            comparison[key]["reaction"]
            == report["fields"]["reaction"]["by_stage"]["recontact"],
            "different force scores",
        )
    return old, trial, comparison, carry


class Transfer(unittest.TestCase):
    def test_prefix_requires_both_trials_and_all_fields(self):
        change = {
            "trials": {
                s: {"first_different_trial": None, "before": 10, "after": 10}
                for s in STAGES
            },
            "changed_fields_by_stage": {"u": ["reverse"]},
        }
        names = ["u", *(str(i) for i in range(21))]
        match = common(change, names)
        self.assertEqual(match["matched_samples"], 1024)
        self.assertEqual(sum(match["matched_trials"].values()), 40)
        with self.assertRaisesRegex(ValueError, "field count"):
            common(change, names[:-1])
        change["trials"]["open"]["first_different_trial"] = 9
        with self.assertRaisesRegex(ValueError, "earlier trials"):
            common(change, names)
        change["trials"]["open"]["first_different_trial"] = None
        change["changed_fields_by_stage"]["u"].append("recontact")
        with self.assertRaisesRegex(ValueError, "earlier field"):
            common(change, names)

    def check_opening(self, route, shortened, reduction, added):
        old, trial, comparison, carry = verified_pair(route)
        self.assertEqual(trial["verdict"]["passed"], 154)
        self.assertTrue(trial["finite_three_level_gate"])
        self.assertEqual(trial["meets_on_prefix"], 22)
        for n, proposals in zip((256, 512, 1024), shortened, strict=True):
            item = trial["levels"][str(n)]
            self.assertEqual(item["step_check"]["shorter_proposals"], proposals)
            self.assertEqual(item["changed_status_entries"], 0)
        a, b = (comparison[key]["reaction"] for key in ("original", "capped"))
        self.assertLess(b["coarse_norm"], a["coarse_norm"])
        self.assertAlmostEqual(1 - b["fine_norm"] / a["fine_norm"], reduction, 6)
        self.assertEqual(
            comparison["fine_norm_change"]["recontact"]["larger"],
            ["plastic_dissipation"],
        )
        self.assertTrue(all(v["dot"] >= 0 for v in carry["trial"].values()))
        self.assertEqual(
            sum(v["attempts"] for v in trial["levels"].values())
            - sum(v["attempts"] for v in old["levels"].values()),
            added,
        )
        return a["observed_order"], b["observed_order"]

    def test_opening_90(self):
        before, after = self.check_opening("opening-90", (33, 16, 5), 0.3910038, 15)
        self.assertGreater(after, before)

    def test_opening_80(self):
        before, after = self.check_opening("opening-80", (33, 14, 4), 0.3213368, 11)
        self.assertLess(after, before)

    def test_alternate_shares_the_entire_recontact(self):
        self.check_opening("alternate", (33, 17, 2), 0.3998889, 28)
        prefix = read(HERE / "weighted-alternate-prefix.json")
        original = HERE / "weighted-step.json"
        alternate = HERE / "weighted-alternate-report.json"
        self.assertEqual(prefix["original_sha256"], sha(original))
        self.assertEqual(prefix["alternate_sha256"], sha(alternate))
        a, b = read(original), read(alternate)
        self.assertEqual(set(prefix["levels"]), {"256", "512", "1024"})
        for n, entry in prefix["levels"].items():
            self.assertEqual(entry["matched_samples"], 1024)
            self.assertEqual(entry["fields"], sorted(a["fields"]))
            self.assertIn("reverse", entry["changed_after_recontact"]["u"])
            for run in (a, b):
                self.assertEqual(
                    entry["matched_trials"],
                    {s["stage"]: s["attempts"] for s in run["levels"][n]["stages"][:4]},
                )
        for key in a["fields"]:
            for stage in STAGES[:4]:
                self.assertEqual(
                    a["fields"][key]["by_stage"][stage],
                    b["fields"][key]["by_stage"][stage],
                )


if __name__ == "__main__":
    unittest.main()
