"""Check the additional C-01 trials without the large field archives."""

import unittest

from fixed_transfer import stage_verdict
from route_report import HASHES, HERE, PATHS, read, require, sha
from stage_table import render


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
    def test_opening_90(self):
        old, trial, comparison, carry = verified_pair("opening-90")
        self.assertEqual(trial["verdict"]["passed"], 154)
        self.assertTrue(trial["finite_three_level_gate"])
        self.assertEqual(trial["meets_on_prefix"], 22)
        for n, proposals in ((256, 33), (512, 16), (1024, 5)):
            item = trial["levels"][str(n)]
            self.assertEqual(item["step_check"]["shorter_proposals"], proposals)
            self.assertEqual(item["changed_status_entries"], 0)
        a, b = (comparison[key]["reaction"] for key in ("original", "capped"))
        self.assertLess(b["coarse_norm"], a["coarse_norm"])
        self.assertAlmostEqual(1 - b["fine_norm"] / a["fine_norm"], 0.3910038, 6)
        self.assertEqual(
            comparison["fine_norm_change"]["recontact"]["larger"],
            ["plastic_dissipation"],
        )
        self.assertTrue(all(v["dot"] >= 0 for v in carry["trial"].values()))
        self.assertEqual(
            sum(v["attempts"] for v in trial["levels"].values())
            - sum(v["attempts"] for v in old["levels"].values()),
            15,
        )


if __name__ == "__main__":
    unittest.main()
