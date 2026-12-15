"""Independent checks of pairing, frame alignment and values in the trial joint view."""

import base64
import json
import math
import re
import unittest

from scripts import trial_pack as pack
from scripts import trial_seam as seam


class Joint(unittest.TestCase):
    def setUp(self):
        raw = (pack.EXAMPLES / (pack.CONTACT[0] + ".json")).read_bytes()
        self.mesh = json.loads(raw)
        self.samples = []
        for j, key in enumerate(seam.CASES):
            names = seam.WATER if j == 2 else seam.STAGES
            self.samples.append(
                {
                    "id": key,
                    "title": key,
                    "downloads": {"mesh.json": base64.b64encode(raw).decode("ascii")},
                    "frames": [{"name": n} for n in names],
                    "displacements_m": [
                        [[j, t, i * 0.001] for i in range(len(self.mesh["nodes"]))]
                        for t in range(len(names))
                    ],
                }
            )

    def test_coordinates_match_even_if_input_order_changes(self):
        self.mesh["node_sets"]["Seam:a"].reverse()
        self.mesh["node_sets"]["Seam:b"].sort()
        pairs = seam.pairs(self.mesh)
        self.assertEqual(
            [p[:2] for p in pairs],
            [
                [6, 14],
                [27, 41],
                [7, 15],
                [28, 42],
                [30, 37],
                [33, 36],
                [4, 12],
                [31, 35],
                [5, 13],
            ],
        )
        for a, b, *xyz in pairs:
            self.assertEqual(self.mesh["nodes"][a], xyz)
            self.assertEqual(self.mesh["nodes"][b], xyz)

    def test_reversed_sides(self):
        sets = self.mesh["node_sets"]
        sets["Seam:a"], sets["Seam:b"] = sets["Seam:b"], sets["Seam:a"]
        with self.assertRaisesRegex(ValueError, "side"):
            seam.pairs(self.mesh)

    def test_malformed_interface(self):
        ids = self.mesh["node_sets"]["Seam:a"]
        for replacement in (ids[1], -1, False, 0.25, len(self.mesh["nodes"])):
            with self.subTest(replacement=replacement), self.assertRaises(ValueError):
                ids[0] = replacement
                seam.pairs(self.mesh)

    def test_geometry_and_units(self):
        for key in ("axis", "units", "tetrahedra10"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                seam.pairs(dict(self.mesh, **{key: []}))
        self.mesh["nodes"][30][0] += 1e-8
        with self.assertRaisesRegex(ValueError, "point"):
            seam.pairs(self.mesh)

    def test_numbering_must_match_across_examples(self):
        nodes = self.mesh["nodes"]
        nodes[4], nodes[5] = nodes[5], nodes[4]
        self.samples[1]["downloads"]["mesh.json"] = base64.b64encode(
            json.dumps(self.mesh).encode()
        ).decode()
        with self.assertRaisesRegex(ValueError, "numbering"):
            seam.catalog(self.samples)

    def test_water_stages(self):
        self.samples[2]["frames"][1], self.samples[2]["frames"][2] = (
            self.samples[2]["frames"][2],
            self.samples[2]["frames"][1],
        )
        with self.assertRaisesRegex(ValueError, "sequence"):
            seam.catalog(self.samples)
        with self.assertRaisesRegex(ValueError, "samples"):
            seam.catalog(self.samples[:2])

    def test_invalid_fields(self):
        field = self.samples[1]["displacements_m"]
        for vector in (
            (1, 2),
            (1, None, 3),
            (1, 2, math.inf),
            (True, 2, 0),
            (1, 2, math.nan),
        ):
            field[4][12] = vector
            with (
                self.subTest(vector=vector),
                self.assertRaisesRegex(ValueError, "displacement"),
            ):
                seam.catalog(self.samples)
        field[4].pop()
        with self.assertRaisesRegex(ValueError, "node count"):
            seam.catalog(self.samples)
        field.pop(4)
        with self.assertRaises(ValueError):
            seam.catalog(self.samples)

    def test_export_all_frames(self):
        self.samples[2]["title"] = "</script>"
        text = seam.render(self.samples).decode()
        self.assertEqual(text.count("</script>"), 1)
        (data,) = re.findall(r"^const seam=(.+);$", text, re.MULTILINE)
        result = json.loads(data)
        self.assertEqual(result["cases"][2]["title"], "</script>")
        count = 0
        for i, case in enumerate(result["cases"]):
            for t, f in enumerate(case["frames"]):
                self.assertEqual(f["name"], self.samples[i]["frames"][t]["name"])
                self.assertEqual(len(f["values"]), 9)
                for (a, b, *_), pair in zip(result["grid"], f["values"], strict=True):
                    self.assertEqual(pair, [[i, t, a * 0.001], [i, t, b * 0.001]])
                    count += 1
        self.assertEqual(count, 207)
