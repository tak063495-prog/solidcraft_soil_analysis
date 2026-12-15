"""Keep the published 830–851 comparison independent of later runs."""

import unittest
from unittest.mock import patch

import chain_view as view


class ChainDepth(unittest.TestCase):
    def test_stable_chart(self):
        html = view.render(view.DEPTH_END)
        self.assertEqual(html, view.DEPTH_FILE.read_bytes())
        for name in (
            b"depth4_hi_1e-18",
            b"depth5_hi_1e-18",
            b"2,260",
            b"grid-template-rows:repeat(11,",
            b'id="depthStart"',
        ):
            self.assertIn(name, html)
        self.assertNotIn(b"__", html)
        with (
            patch.object(view, "DEPTH_HASH", "wrong"),
            self.assertRaisesRegex(ValueError, "unverified"),
        ):
            view.render(view.DEPTH_END)

    def test_preserve_prior_and_both_signed_paths(self):
        rows = view.payload(view.DEPTH_END)["steps"]
        self.assertEqual(len(rows), 44)
        self.assertEqual(rows[:40], view.payload(view.GRAM_END)["steps"])
        self.assertFalse(any("cross" in r for r in rows))
        for r in rows[40:]:
            raw = view.load(view.output(r["step"]))["sides"][r["side"]]["after"]
            self.assertEqual(
                r["depths"],
                {850: [35882729, 33453848], 851: [39968469, 37233599]}[r["step"]],
            )
            self.assertEqual(r["terms"][1], min(r["depths"]))
            self.assertEqual(r["patch"], raw["patch_radius_upper"])
            self.assertEqual(r["former"], raw["global_radius_upper"])
            self.assertEqual(sum(r["terms"]), r["after"][1])
            self.assertGreater(r["saved"][0], 10**8)
            self.assertLess(r["after"][1], 10**8)
            for k in (
                "gram4_radius_upper",
                "gram5_radius_upper",
                "depth",
                "last",
                "radius_upper",
            ):
                with self.assertRaises(ValueError):
                    view.projections({**raw, k: 0})

    def test_mixed_and_sum_are_separate(self):
        row = {
            "center_floor": 3,
            "radius_upper": 5,
            "history_upper": 3,
            "lower": 0,
            "upper": 10,
            "sum_upper": 12,
            "patch_mixed_upper": 11,
            "mixed_upper": 10,
        }
        self.assertEqual(view.terms(row), [4, 5, 3])
        self.assertEqual(view.mixed_terms(row), [12, 11, 10])
        self.assertEqual(
            view.terms(dict(row, patch_mixed_upper=14, mixed_upper=13, upper=12)),
            [4, 5, 3],
        )
        for k, v in (
            ("sum_upper", 13),
            ("mixed_upper", 12),
            ("patch_mixed_upper", 9),
            ("upper", 12),
            ("patch_mixed_upper", None),
        ):
            with self.assertRaises(ValueError):
                view.terms({**row, k: v})
