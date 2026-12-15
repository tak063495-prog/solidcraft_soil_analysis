"""All released rows, including two distinct restarts and the area bound."""

import unittest
from unittest.mock import patch

import numpy as np
from chain_view import (
    DETAIL,
    DETAIL_END,
    GRAM,
    GRAM_END,
    REFINED,
    load,
    output,
    payload,
    render,
    terms,
)
from direction_balance import prior_files


class ChainDetail(unittest.TestCase):
    def test_gram_distribution(self):
        html = render(GRAM_END)
        self.assertEqual(GRAM.read_bytes(), html)
        self.assertIn(b"patch_quadrature_hi_1e-18", html)
        self.assertIn(b"grid-template-rows:repeat(10,", html)
        self.assertIn(b"2,262", html)
        self.assertNotIn(b"__", html)
        rows = payload(GRAM_END)["steps"]
        self.assertEqual(len(rows), 40)
        self.assertEqual(rows[:36], payload(DETAIL_END)["steps"])
        self.assertEqual([r["step"] for r in rows if "patch" in r], [849, 849])
        for r in rows[-4:]:
            a = load(output(r["step"]))["sides"][r["side"]]["after"]
            self.assertEqual(sum(r["terms"]), a["upper"])
            self.assertEqual(r["former"], a["global_radius_upper"])
            if r["step"] == 849:
                self.assertEqual(
                    (r["former"], r["patch"], r["terms"][1]),
                    (62715464, 38729099, 32069935),
                )
        with (
            patch("chain_view.GRAM_HASH", "invalid"),
            self.assertRaisesRegex(ValueError, "unverified"),
        ):
            render(GRAM_END)

    def test_stable_comparisons(self):
        data = payload(DETAIL_END)
        self.assertEqual(len(data["steps"]), 36)
        self.assertEqual(set(data["initial"]), {"841", "846"})
        self.assertEqual({r["step"] for r in data["steps"] if "former" in r}, {847})
        for r in data["steps"]:
            step, side = r["step"], r["side"]
            file = (
                REFINED
                if step == 830
                else prior_files(DETAIL_END + 1).get(step, output(step))
            )
            row = load(file)["sides"][side]
            a = row["after"]
            self.assertEqual(
                r["terms"],
                [a["center_floor"] + 1, a["radius_upper"], a.get("history_upper", 0)],
            )
            self.assertEqual(sum(r["terms"]), a["upper"])
            self.assertEqual(
                np.array(r["ticks"])[np.argsort(data["nodes"])].ravel().tolist(),
                row["correction"],
            )
            if step == 847:
                self.assertEqual(r["former"], a["global_radius_upper"])
                self.assertLess(r["terms"][1], r["former"])
            if step in {841, 846}:
                base = load(output(step))["sides"][side]["after"]
                self.assertEqual(
                    data["initial"][str(step)][side], [base["lower"], base["upper"]]
                )
                self.assertLess(base["lower"], 10**8)
                self.assertGreater(base["upper"], 10**8)
                self.assertLess(r["after"][1], 10**8)

    def test_tamper(self):
        report = load(output(DETAIL_END))["sides"]["plus"]["after"]
        for k in ("upper", "lower", "center_floor", "history_upper", "radius_upper"):
            with self.assertRaises(ValueError):
                terms({**report, k: report[k] + 1})
        with (
            patch("chain_view.DETAIL_HASH", "invalid"),
            self.assertRaisesRegex(ValueError, "unverified"),
        ):
            render(DETAIL_END)
        with self.assertRaisesRegex(ValueError, "unverified"):
            render(DETAIL_END + 1)

    def test_distribution(self):
        html = render(DETAIL_END)
        self.assertEqual(DETAIL.read_bytes(), html)
        self.assertNotIn(b"__", html)
        self.assertIn(b"left:0.5%", html)
        self.assertIn(b"restartNote(step)", html)
        self.assertIn(b"2,264", html)
