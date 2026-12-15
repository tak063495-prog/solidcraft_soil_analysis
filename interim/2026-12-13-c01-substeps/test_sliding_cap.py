"""Keep the proposal isolated and compare the complete 0.75 triplets only."""

import copy
import unittest

from sliding_cap import LEVELS, MODES, configuration, read, settings
from sliding_cap_audit import OUT, expand, validate


class SlidingCap(unittest.TestCase):
    def test_settings_are_local(self):
        for n in LEVELS:
            floor = settings(n, "floor")
            for mode in MODES:
                config = configuration(n, mode)
                expected = copy.deepcopy(floor)
                rules = expected["settings"]["boundary_refinements"]
                rules["shear"]["cap_sliding_increment"] = True
                if mode == "restored":
                    del rules["return"], rules["reverse"]
                self.assertEqual(config, expected)
        for level, mode in [(64, "restored"), (512, "floor")]:
            with self.assertRaisesRegex(ValueError, "wrong sliding study"):
                configuration(level, mode)

    def test_bad_width_profile(self):
        self.assertEqual(len(expand({"runs": [[256, [0.5, 0.5]]]}, 256)), 256)
        for runs in (
            [[255, [1]]],
            [[256, [0, 1]]],
            [[256, [0.5]]],
            [[1, [1]], [1, [1]]],
        ):
            with self.assertRaisesRegex(ValueError, "widths"):
                expand({"runs": runs}, 256)

    def test_complete_and_different_failures(self):
        data = read(OUT)
        validate(data)
        for key, count, first in (
            ("256", 149, 244),
            ("512", 271, 189),
            ("1024", 543, 189),
        ):
            shared = data["shared"][key]
            self.assertEqual(shared["common_prefix"], 1024)
            self.assertEqual(
                shared["first_difference"], {"stage": "reverse", "sample": 1}
            )
            self.assertFalse(any(shared["category_mismatches"].values()))
            self.assertEqual(data["limits"][key]["first_changed_interval"], first)
            self.assertEqual(data["limits"][key]["largest_subsequent_width"], 0.5)
            self.assertEqual(
                data["shear"]["widths_times_N"][key]["counts"]["sliding"], count
            )
        for mode, passed, smaller in (("uniform", 151, 8), ("restored", 154, 7)):
            trial = data["cases"][mode]["trial"]
            gate = data["cases"][mode]["gate"]
            self.assertTrue(
                all(r["complete"] and r["within_cap"] for r in trial["levels"].values())
            )
            self.assertEqual(trial["verdict"]["passed"], passed)
            self.assertEqual(trial["meets_on_prefix"], 22)
            self.assertEqual(gate["smaller"], smaller)
            self.assertFalse(gate["candidate"])
            coarse = gate["comparison"]["plastic_dissipation"]["common"]["coarse"]
            if mode == "restored":
                self.assertTrue(trial["passed"])
                self.assertAlmostEqual(coarse["change"], 0.11328099, places=7)
            else:
                self.assertFalse(trial["passed"])
                self.assertLess(coarse["change"], 0)
                for stage in ("reverse", "reload", "return"):
                    self.assertLess(
                        trial["fields"]["plastic_dissipation"]["by_stage"][stage][
                            "cosine"
                        ],
                        0,
                    )

    def test_failed_archive_checks(self):
        def broken(mutate, match):
            data = read(OUT)
            mutate(data)
            with self.assertRaisesRegex(ValueError, match):
                validate(data)

        broken(
            lambda d: d["build"]["source_sha256"].update({"src/stages.rs": "invalid"}),
            "experiment",
        )
        broken(
            lambda d: d["cases"]["restored"]["trial"]["levels"]["512"][
                "receipt"
            ].update({"input.json": "invalid"}),
            "sliding input",
        )
        broken(
            lambda d: d["cases"]["uniform"]["gate"].update(smaller=-1), "wrong decision"
        )
        broken(
            lambda d: d["shared"]["256"].update(common_prefix=1023), "recontact prefix"
        )
        broken(
            lambda d: d["shear"]["widths_times_N"]["512"]["counts"].update(sliding=0),
            "different shear counts",
        )
        broken(
            lambda d: d["cases"]["uniform"]["trial"]["levels"].pop("1024"),
            "missing levels",
        )
        broken(
            lambda d: d["limits"]["512"].update(largest_subsequent_width=1), "cap check"
        )
        broken(
            lambda d: d["shear"]["metrics"]["reaction"]["windows"]["sliding"].update(
                interaction=1
            ),
            "shear terms",
        )
