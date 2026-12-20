"""Regression checks for multiple roots, subdivided slip and the end of the chain."""

import copy
import unittest

from scripts import trial_corrections as corrections
from scripts import trial_response as report
from scripts import trial_validation as app


class Response(unittest.TestCase):
    def test_matching_load(self):
        curve = app.evidence("turning.json")
        roots = app.evidence("roots.json")
        context = app.evidence("turns.json")
        next_load = app.evidence("after.json")
        report.response(curve, roots, context, next_load)
        for key in ("residual", "work"):
            altered = copy.deepcopy(roots)
            altered["rows"][1][key] = 1.0
            with self.assertRaises(ValueError):
                report.response(curve, altered, context, next_load)
        roots["distance_mm"][0][1] = 0.0
        with self.assertRaises(ValueError):
            report.response(curve, roots, context, next_load)

    def test_checkpoint_and_rust(self):
        curve, roots = app.evidence("turning.json"), app.evidence("roots.json")
        context = app.evidence("turns.json")
        later = app.evidence("after.json")
        for key in (
            "increments",
            "progress",
            "relative_free_residual",
            "reaction_error_kn",
            "stress_error_kpa",
        ):
            altered = copy.deepcopy(roots)
            altered["rows"][3]["rust"][key] = 2.0
            with self.assertRaises(ValueError):
                report.response(curve, altered, context, later)
        curve["prefix"] += 1
        with self.assertRaises(ValueError):
            report.response(curve, roots, context, later)

    def test_common_probes(self):
        source = app.evidence("fixed-880.json")["sides"]
        for side in ("plus", "minus"):
            full = app.evidence(f"whole-{side}.json")
            fine = app.evidence(f"fine-{side}.json")
            for depth in (3, 4):
                doc = app.evidence(f"probes{depth}-{side}.json")
                args = depth, side, full, fine, source[side]["record"]
                report.probe_summary(doc, *args)
                changed = copy.deepcopy(doc)
                changed["rows"][-1][4] = float("nan")
                with self.assertRaises(ValueError):
                    report.probe_summary(changed, *args)
                doc["rows"][1][0] += 1
                with self.assertRaises(ValueError):
                    report.probe_summary(doc, *args)

    def test_consistent_subdivision(self):
        chain = app.FILES["fixed-880.json"]
        self.assertEqual(corrections.audit(chain, end=880), 27600)
        for side in ("plus", "minus"):
            rule = app.evidence(f"split8{side}.json")
            full = app.evidence(f"whole-{side}.json")
            fine = app.evidence(f"fine-{side}.json")
            args = full, fine, side, chain, 880
            report.subdivided(rule, *args)
            changed = copy.deepcopy(rule)
            changed["steps"][34]["field"]["upper_ppb"] -= 1
            with self.assertRaises(ValueError):
                report.subdivided(changed, *args)
            with self.assertRaises(ValueError):
                report.subdivided(
                    rule, full, fine, side, app.FILES["fixed-878.json"], 880
                )
            full["rows"][1047][2] = 1e-10
            with self.assertRaises(ValueError):
                report.subdivided(rule, *args)
