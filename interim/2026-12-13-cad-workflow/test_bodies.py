import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import stage_bodies as bodies


class Quantities(unittest.TestCase):
    def setUp(self):
        self.mesh = {
            "nodes": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 6], [0, 0, -18]],
            "tetrahedra": [[0, 1, 2, 3], [0, 2, 1, 4]],
            "regions": [{"id": 7, "body": "A < B & C", "volume_m3": 4}],
            "region_ids": [7, 7],
        }
        a, b = [1, 7, 2, 9, 1], [1, 7, 2, -3, 1]
        self.section = {
            "xyz": self.mesh["nodes"],
            "cells": self.mesh["tetrahedra"],
            "frames": [
                {"cells": data, "active": sum(c is not None for c in data)}
                for data in ([a, b], [a, None], [None, b], [None, None], [a, b])
            ],
        }

    def test_volume_weighted_stress_and_transition(self):
        rows = bodies.summarize(self.mesh, self.section)
        self.assertEqual(
            [r["mean_effective_zz_kpa"] for _, r in rows], [0, 9, -3, None, 0]
        )
        self.assertEqual([r["activated_volume_m3"] for _, r in rows], [0, 0, 3, 0, 4])
        self.assertEqual([r["deactivated_volume_m3"] for _, r in rows], [0, 3, 1, 3, 0])
        self.assertEqual([r["active_volume_m3"] for _, r in rows], [4, 1, 3, 0, 4])
        page = bodies.render(
            rows, ["start", "removal", "switch", "empty", "restore <model>"]
        )
        self.assertIn("A &lt; B &amp; C", page)
        self.assertIn("restore &lt;model&gt;", page)
        self.assertIn(">—<", page)

    def test_translated_origin(self):
        for pt in self.mesh["nodes"]:
            for axis in range(3):
                pt[axis] += 1e9
        self.assertEqual(
            bodies.summarize(self.mesh, self.section)[0][1]["mesh_volume_m3"], 4
        )

    def test_reversed(self):
        self.mesh["tetrahedra"][1] = [0, 1, 2, 4]
        with self.assertRaisesRegex(ValueError, "tetrahedron"):
            bodies.summarize(self.mesh, self.section)

    def test_unmatched_section(self):
        self.section["cells"] = list(reversed(self.section["cells"]))
        with self.assertRaisesRegex(ValueError, "section"):
            bodies.summarize(self.mesh, self.section)

    def test_missing_region(self):
        self.mesh["region_ids"][0] = 8
        with self.assertRaisesRegex(ValueError, "region"):
            bodies.summarize(self.mesh, self.section)

    def test_altered_fields(self):
        for pos, bad in ((1, 9), (3, float("inf"))):
            with self.subTest(field=pos):
                field = self.section["frames"][0]["cells"][0]
                old = field[pos]
                field[pos] = bad
                with self.assertRaisesRegex(ValueError, "cell field"):
                    bodies.summarize(self.mesh, self.section)
                field[pos] = old


if __name__ == "__main__":
    unittest.main()
