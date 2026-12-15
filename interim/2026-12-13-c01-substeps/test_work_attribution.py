"""Check exact source-to-observation balances without working directories."""

import unittest

import numpy as np
from work_attribution import LEVELS, OUT, PAIRS, STAGES, ZONES, entries, read


class WorkAttribution(unittest.TestCase):
    def test_asymmetric_and_crossing_groups(self):
        # Original gap 1,1,1,1. New gap 3,2,2,0. At step 1 the first
        # level gains 2, at steps 2 and 4 the second level gains 1 and 2.
        data = np.array([[[1] * 4, [0] * 4], [[3] * 4, [0, 1, 1, 3]]], dtype=object)[
            ..., None
        ]
        zones = {"a": (0, 1), "b": (1, 3), "c": (3, 4)}
        groups = {"first": (0, 2), "last": (2, 4)}
        cells, seen = entries(data, zones, groups)
        self.assertEqual(seen, {"first": 11, "last": 2})
        self.assertEqual(cells["a"], {"first": [14, 0], "last": [8, 0]})
        self.assertEqual(cells["b"], {"first": [0, -3], "last": [0, -4]})
        self.assertEqual(cells["c"], {"last": [0, -2]})
        for bad in ({"a": (0, 1)}, {"a": (0, 3), "b": (2, 4)}, {"a": (1, 4)}):
            with self.assertRaisesRegex(ValueError, "interval"):
                entries(data, zones, bad)
        with self.assertRaisesRegex(ValueError, "shape"):
            entries(data.astype(float), zones, groups)

    def test_exact_archive(self):
        data = read(OUT)
        for comparison in data["comparisons"].values():
            for pair in PAIRS:
                item = comparison[pair]
                common = item["common"]
                self.assertEqual(list(item["observed"]), list(STAGES))
                self.assertEqual(list(item["sources"]), list(ZONES))
                self.assertEqual(sum(item["observed"].values()), common["total"])
                for stage, observed in item["observed"].items():
                    self.assertEqual(
                        sum(
                            sum(row.get(stage, ())) for row in item["sources"].values()
                        ),
                        observed,
                    )
                for zone, parts in item["sources"].items():
                    self.assertEqual(
                        common["parts"][zone],
                        list(map(sum, zip(*parts.values(), strict=True))),
                    )
        restored = data["comparisons"]["baseline_to_restored"]["coarse"]
        tail = restored["sources"]["closed_tail"]
        self.assertLess(sum(tail["recontact"]), 0)
        for stage in STAGES[-3:]:
            self.assertGreater(sum(tail[stage]), restored["observed"][stage])
        paired = data["comparisons"]["uniform_to_restored"]["coarse"]
        self.assertEqual(
            [k for k, v in paired["common"]["parts"].items() if any(v)],
            list(STAGES[-3:]),
        )

    def test_reverse_widths(self):
        for levels in read(OUT)["widths_times_N"].values():
            for n in LEVELS:
                self.assertEqual(levels[str(n)]["reverse"], [[256, [1.0] * (n // 256)]])
