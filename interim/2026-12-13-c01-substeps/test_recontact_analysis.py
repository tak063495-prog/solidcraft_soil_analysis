import json
import unittest
from fractions import Fraction

from boundary_report import attempts
from recontact_analysis import (
    CANDIDATE,
    FLOOR,
    HERE,
    LEVELS,
    decisions,
    read,
    schedule,
    sha,
)
from recontact_floor import same_prefix


def row(left, right, accepted=True, **extra):
    return json.dumps(
        {
            "stage": "recontact",
            "accepted": accepted,
            "rolled_back": not accepted,
            "from": left,
            "to": right,
            **extra,
        }
    )


class RecontactStudy(unittest.TestCase):
    def test_trials_distinguish_diagnostics_retries_and_targets(self):
        x = [row(0, 0.5), row(0.5, 1)]
        y = [row(0, 0.5, residual=1e-12), row(0.5, 1)]
        self.assertIsNone(schedule(x, y)["first_changed_move"])
        z = [row(0, 1, False), *y]
        info = schedule(x, z)
        self.assertEqual(info["first_changed_move"]["index"], 1)
        self.assertIsNone(info["first_changed_accepted_target"])
        self.assertEqual(info["common_targets"], 2)
        r = schedule(x, [row(0, 0.25), row(0.25, 1)])
        self.assertEqual(r["first_changed_accepted_target"]["after"], 0.25)
        self.assertEqual(r["common_targets"], 1)
        for bad in (
            [row(0, 1, rolled_back=True)],
            [row(0, 1, False)],
            [row(0.5, 1)],
            [row(0, 1), row(1, 1)],
        ):
            with self.assertRaises(ValueError):
                decisions(bad)

    def test_detect_bad_rejection_count_and_bad_total(self):
        level = read(CANDIDATE)["levels"]["512"]
        with self.assertRaisesRegex(ValueError, "totals"):
            attempts({**level, "attempts": level["attempts"] - 1})
        level["stages"][2]["rejections"]["synthetic"] = 1
        with self.assertRaisesRegex(ValueError, "trials"):
            attempts(level)

    def test_attempts_rebuild_from_each_level(self):
        data = read(HERE / "recontact-analysis.json")
        prior, current = read(CANDIDATE), read(FLOOR)
        self.assertEqual(data["before_sha256"], sha(CANDIDATE))
        self.assertEqual(data["after_sha256"], sha(FLOOR))
        for n in map(str, LEVELS):
            same_prefix(current["comparisons"][n])
            counts = data["schedule"][n]
            for i, r in enumerate((prior, current)):
                level = r["levels"][n]
                self.assertEqual(
                    attempts(level)[3],
                    [
                        sum((counts["accepted"][i], counts["rejections"][i])),
                        counts["rejections"][i],
                    ],
                )
                self.assertEqual(attempts(level)[-1][0], level["attempts"])
                self.assertLessEqual(counts["common_targets"], counts["accepted"][i])
                for stage in level["stages"]:
                    self.assertLessEqual(stage["max_force"], 1e-10)
                    self.assertLessEqual(stage["max_slip_ratio"], 1.0)
                    self.assertLessEqual(stage["max_work_ratio"], 1.0)

    def test_exact_margins_connect_to_previous_study(self):
        old = read(HERE / "boundary-reaction.json")
        data = read(HERE / "recontact-analysis.json")
        self.assertEqual(old["split"], data["split"])
        self.assertEqual(old["metrics"]["after"], data["metrics"]["before"])
        self.assertEqual(
            data["metrics"]["after"],
            read(FLOOR)["fields"]["reaction"]["by_stage"]["recontact"],
        )

        def rational(result, key, label):
            r = result["integer_numerators"][key]
            return Fraction(int(r[label]), 1 << result["denominator_power_of_two"])

        parts = data["integer_numerators"]
        for phase, v in parts.items():
            self.assertEqual(
                rational(old, phase, "after"), rational(data, phase, "before")
            )
            self.assertEqual(
                int(v["after"]) - int(v["before"]),
                sum(map(int, v["by_level"].values())),
            )
        for label in ("before", "after"):
            self.assertEqual(
                int(parts["all"][label]),
                sum(int(parts[p][label]) for p in ("open", "closing", "closed")),
            )
        for n in map(str, LEVELS):
            self.assertEqual(
                int(parts["all"]["by_level"][n]),
                sum(
                    int(parts[p]["by_level"][n]) for p in ("open", "closing", "closed")
                ),
            )
