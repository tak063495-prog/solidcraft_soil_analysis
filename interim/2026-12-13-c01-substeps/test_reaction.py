import unittest
import xml.etree.ElementTree as ET

import numpy as np
from reaction import CONTROL, GRID, HERE, MESH, TRIAL, evaluate, pair, phases, read, sha
from reaction_plot import render


class ReactionTests(unittest.TestCase):
    def setUp(self):
        self.states = np.zeros((6, GRID + 1, 32), dtype=np.uint8)
        self.states[:, 1:, 0] = 1
        self.states[:, GRID:] = 2

    def test_split_and_matching_status(self):
        split = phases(self.states)
        self.assertEqual((split["first"], split["full"]), (1, GRID))
        self.states[0, 1, 0] = 2
        with self.assertRaisesRegex(ValueError, "different contact"):
            phases(self.states)
        self.states[:, 1, 0] = 0
        self.states[:, 5, 0] = 0
        with self.assertRaisesRegex(ValueError, "nonmonotone"):
            phases(self.states)

    def test_full_stage_excludes_parent_and_empty_phases(self):
        delta = np.zeros((GRID + 1, 54, 3))
        delta[0, 1, 1] = 50
        delta[1, 3, 0] = 3
        delta[-1, 4, 1] = 4
        row = pair(delta, phases(self.states))
        self.assertEqual(row["total_kn2"], 25)
        self.assertEqual(row["phase_kn2"], {"open": 0, "closing": 25, "closed": 0})
        self.assertEqual(row["parent_norm_kn"], 50)
        self.assertEqual(row["peak_grid"], GRID)
        self.assertEqual(row["peak_node"], 4)
        self.assertEqual(row["axis_kn2"], [9, 16, 0])
        delta[0, 1, 1] = np.nan
        with self.assertRaisesRegex(ValueError, "invalid reactions"):
            pair(delta, phases(self.states))

    def test_missing_verdict_or_wrong_norm_is_rejected(self):
        series = np.zeros((3, GRID + 1, 54, 3))
        report = {"points": GRID, "meets": False}
        with self.assertRaisesRegex(ValueError, "verdict"):
            evaluate(series, phases(self.states), report)
        report.update(meets=True, coarse_norm=1.0)
        with self.assertRaisesRegex(ValueError, "metric"):
            evaluate(series, phases(self.states), report)

    def test_signed_margins_and_grid_evidence(self):
        result = read(HERE / "reaction.json")
        self.assertEqual(result["control_sha256"], sha(CONTROL))
        self.assertEqual(result["candidate_sha256"], sha(TRIAL))
        self.assertEqual(result["mesh_sha256"], sha(MESH))
        self.assertEqual(
            result["split"],
            {"first": 231, "full": 235, "contact_counts": [10, 19, 23, 31, 32]},
        )
        for label, source, expected in [
            ("original", CONTROL, 0.18767791),
            ("quarter", TRIAL, -0.02586969),
        ]:
            study = result["studies"][label]
            metric = read(source)["fields"]["reaction"]["by_stage"]["recontact"]
            self.assertAlmostEqual(
                sum(study["coarse_minus_fine_kn2"].values()) * 1e12, expected
            )
            self.assertEqual(metric["meets"], expected > 0)
            for key, peak, node in [("coarse", 241, 18), ("fine", 238, 49)]:
                values = study["pairs"][key]
                self.assertEqual(
                    (values["peak_grid"], values["peak_node"]), (peak, node)
                )
                for group in ("grid_kn2", "node_kn2", "axis_kn2"):
                    self.assertAlmostEqual(
                        sum(values[group]) * 1e12, metric[key + "_norm"] ** 2 * 1e12
                    )
                self.assertGreater(
                    values["phase_kn2"]["closed"] / values["total_kn2"], 0.94
                )
        self.assertEqual(result["same_level_changes"]["256"]["peak_grid"], 232)

    def test_svg_reproduces_record(self):
        svg = render(read(HERE / "reaction.json"))
        self.assertEqual(svg, (HERE / "reaction.svg").read_text(encoding="utf8"))
        root = ET.fromstring(svg)
        self.assertEqual(len(root.findall(".//{*}polyline")), 2)
        self.assertIn("-0.025870", svg)
        self.assertIn("+0.187678", svg)
