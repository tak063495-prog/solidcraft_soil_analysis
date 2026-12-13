import json
import unittest

from fixed_comparison import (
    HERE,
    LEVELS,
    controls,
    read,
    sha,
    stage_verdict,
    transition,
)


def trial(**changes):
    row = {
        "stage": "open",
        "accepted": True,
        "reason": "accepted",
        "rolled_back": False,
        "path": {"event": None, "next": 0.1},
    }
    row.update({"from": 0.1, "to": 0.2})
    row.update(changes)
    return json.dumps(row).encode()


class FixedComparison(unittest.TestCase):
    def test_only_a_common_attempt_can_be_compared(self):
        a = trial()
        b = trial(accepted=False, rolled_back=True, reason="cutback")
        self.assertEqual(transition([a, a], [a, b], 2)["trial"], 2)
        for rows, i in (
            ([a, b], None),
            ([a, b], 1),
            ([b, b], 2),
            ([a, trial(to=0.25)], 2),
            ([a], 2),
        ):
            with self.assertRaises(ValueError):
                transition([a, a], rows, i)

    def check_record(self, route):
        driver, old, new = controls(route)
        record = read(HERE / f"fixed-comparison-{route}.json")
        self.assertEqual(record["old_driver_sha256"], driver)
        self.assertEqual(record["new_driver_sha256"], new["driver_sha256"])
        self.assertEqual(
            record["new_sha256"], sha(HERE / f"fixed-transfer-{route}.json")
        )
        self.assertEqual(record["new_verdict"], stage_verdict(new))
        self.assertEqual(record["old_verdict"], stage_verdict(old))
        self.assertEqual(
            record["split"],
            {"first": 236, "full": 239, "contact_counts": [10, 20, 24, 32]},
        )
        for n, first in zip(LEVELS, [112, 105, 158], strict=True):
            k = str(n)
            change = record["levels"][k]
            self.assertEqual(change["before"], old["levels"][k]["attempts"])
            self.assertEqual(change["after"], new["levels"][k]["attempts"])
            self.assertEqual(change["difference"], change["after"] - change["before"])
            for name in ("geostatic", "shear"):
                self.assertIsNone(change["by_stage"][name]["first_different_trial"])
                self.assertTrue(
                    all(
                        name not in stages
                        for stages in change["changed_fields_by_stage"].values()
                    )
                )
            first_change = change["first_opening_change"]
            self.assertEqual(first_change["trial"], first)
            self.assertTrue(first_change["earlier"]["accepted"])
            self.assertFalse(first_change["fixed"]["accepted"])
            self.assertTrue(first_change["fixed"]["rolled_back"])
            event, _ = first_change["fixed"]["event"]
            self.assertTrue(first_change["from"] < event < first_change["to"])
            for key in ("from_total_displacement", "from_reported_strain"):
                pieces = [stage[key] for stage in change["volume"].values()]
                self.assertEqual(sum(item["components"] for item in pieces), 580608)
                self.assertLessEqual(
                    max(item["max_binary64_steps"] for item in pieces), 1
                )
        return record

    def test_alternate_shares_the_first_four_stages(self):
        record = self.check_record("alternate")
        self.assertEqual(record["new_verdict"]["passed"], 154)
        self.assertEqual(
            [row["same_before_reversal"] for row in record["levels"].values()],
            [1916, 2793, 4810],
        )
        self.assertEqual(
            [row["difference"] for row in record["levels"].values()], [-33, -24, -10]
        )
        other = read(HERE / "fixed-comparison-original.json")
        self.assertEqual(record["reaction"], other["reaction"])

    def test_original_reaction_differences_are_closer_together(self):
        record = self.check_record("original")
        self.assertEqual(record["new_verdict"]["passed"], 154)
        self.assertEqual(
            [row["difference"] for row in record["levels"].values()], [-28, -31, -18]
        )
        previous = record["previous_reaction"]
        current = record["reaction"]["metrics"]
        self.assertGreater(current["fine_norm"], previous["fine_norm"])
        self.assertLess(current["coarse_norm"], previous["coarse_norm"])
        self.assertTrue(0 < current["observed_order"] < 0.06)
