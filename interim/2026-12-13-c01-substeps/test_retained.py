"""Validate small retained summaries without the multi-gigabyte field streams."""

import json
import math
import unittest

import numpy as np
from carry import decompose
from profiles import GRID, LABELS, STAGES, previous, render
from uniform import HERE, ROUTES, read, sha
from balance import enforce


class Retained(unittest.TestCase):
    def test_raw_and_nested_totals(self):
        report = read(HERE / "report.json")
        carry = read(HERE / "carry.json")
        self.assertEqual(carry["study_sha256"], sha(HERE / "report.json"))
        attempts = accepted = points = 0
        for route in ROUTES:
            row = report["routes"][route]
            self.assertEqual(row["common_coordinates"], len(STAGES) * GRID)
            self.assertEqual(row["meets_on_prefix"], 11)
            self.assertFalse(row["finite_three_level_gate"])
            self.assertEqual(set(row["fields"]), set(LABELS))
            self.assertEqual(
                sum(field["common"]["meets"] for field in row["fields"].values()), 11
            )
            for entry in row["levels"].values():
                self.assertTrue(entry["complete"])
                self.assertEqual(
                    entry["accepted"], sum(s["accepted"] for s in entry["stages"])
                )
                self.assertEqual(
                    entry["attempts"], sum(s["attempts"] for s in entry["stages"])
                )
                for s in entry["stages"]:
                    self.assertLessEqual(s["attempts"], 1787)
                    self.assertEqual(
                        s["attempts"], s["accepted"] + sum(s["rejections"].values())
                    )
                    self.assertEqual(s["last_accepted"], 1)
                    self.assertLessEqual(
                        max(s["max_slip_ratio"], s["max_work_ratio"]), 1
                    )
                enforce(entry["reassembly"]["maxima"])
                points += entry["reassembly"]["measured"]
                accepted += entry["accepted"]
                attempts += entry["attempts"]
            spot = carry["routes"][route]
            self.assertEqual((spot["point"], spot["first_sample_closed"]), (4, 237))
            for name, metrics in spot["fields"].items():
                cosine = row["fields"][name]["common"]["cosine"]
                for value in [
                    math.fsum(metrics["terms"].values()),
                    math.fsum(metrics["by_point"]),
                    metrics["cosine"],
                ]:
                    self.assertAlmostEqual(value, cosine, 12)
        self.assertEqual((attempts, accepted, points), (32967, 30109, 10752))

    def test_carry_boundary(self):
        a = np.zeros((7 * GRID, 32))
        b = a.copy()
        c = a.copy()
        a[4 * GRID - 1 :, 4] = 2
        c[4 * GRID - 1 :, 4] = 1
        m = decompose((a, b, c))
        self.assertAlmostEqual(m["cosine"], -1.0)
        self.assertAlmostEqual(m["terms"]["carried_both"], -(3 * GRID) / (3 * GRID + 1))
        self.assertAlmostEqual(m["terms"]["changed_both"], 0.0)
        with self.assertRaises(ValueError):
            decompose((a, a, a))

    def test_offline_review(self):
        html = (HERE / "review.html").read_text(encoding="utf8")
        payload = json.loads(
            html.split('<script id="study" type="application/json">')[1].split(
                "</script>"
            )[0]
        )
        self.assertEqual(render(payload), html)
        self.assertEqual(payload["report_sha256"][0], sha(HERE / "report.json"))
        report = read(HERE / "report.json")
        for route in ROUTES:
            display = payload["routes"][route]
            old_sha, prior = previous(route)
            self.assertEqual(display["previous_sha256"], old_sha)
            for k, m in display["fields"].items():
                self.assertEqual(m["previous"], prior[k])
                ref = report["routes"][route]["fields"][k]
                self.assertEqual(m["common"], ref["common"])
                for stage, d in zip(STAGES, m["stages"], strict=True):
                    for key, value in ref["by_stage"][stage].items():
                        if key != "points":
                            self.assertEqual(d[key], value)
