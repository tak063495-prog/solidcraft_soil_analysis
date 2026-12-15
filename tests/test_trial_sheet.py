"""Check the headline results without a browser or solver."""

import json
import math
import re
import unittest

from scripts import trial_sheet as sheet


def fixture():
    cases = []
    for name, count in zip(sheet.ORDER, (3, 3, 7, 7, 9), strict=True):
        n = 12 if count == 3 else 54
        frames = []
        history = []
        for i in range(count):
            u = [[0.0] * 3 for _ in range(n)]
            u[0][0] = 3.0
            u[0][1] = 4.0
            u[1][2] = -4.0
            history.append(u)
            frames.append(
                {
                    "name": "initial_equilibrated" if i == 0 else "shear",
                    "frame_index": i,
                    "active_nodes": n,
                    "max_total_norm_mm": 5000.0,
                    "max_total_norm_node": 0,
                    "min_total_z_mm": -4000.0,
                    "min_total_z_node": 1,
                }
            )
        cases.append(
            {
                "id": name,
                "title": "Example </script>",
                "frames": frames,
                "displacements_m": history,
                "accepted": 12,
                "rejected": 3,
                "fingerprint": "a" * 64,
                "downloads": "not for sheets",
            }
        )
    return cases


class TestSheet(unittest.TestCase):
    def test_render(self):
        data = fixture()
        page = sheet.render(data).decode()
        self.assertEqual(page.count("</script>"), 1)
        self.assertNotIn("not for sheets", page)
        (value,) = re.findall(r"^const \[samples,names\]=(.+);$", page, re.MULTILINE)
        cases, names = json.loads(value)
        self.assertEqual(names, sheet.LABEL)
        self.assertEqual(cases[0]["title"], data[0]["title"])
        self.assertEqual(sum(len(s["frames"]) for s in cases), 29)

    def test_missing_or_reordered(self):
        cases = fixture()
        for invalid in (cases[:-1], cases[::-1], cases[:2] + cases[1:4]):
            with self.assertRaises(ValueError):
                sheet.render(invalid)
        cases[-1]["displacements_m"].pop()
        with self.assertRaises(ValueError):
            sheet.render(cases)

    def test_identity_and_frame(self):
        for key, value in (("fingerprint", "a" * 63), ("frames", [])):
            data = fixture()
            data[0][key] = value
            with self.assertRaises(ValueError):
                sheet.render(data)
        for key, value in (("frame_index", 4), ("name", "bad"), ("active_nodes", 53)):
            data = fixture()
            data[-1]["frames"][0][key] = value
            with self.assertRaises(ValueError):
                sheet.render(data)

    def test_inconsistent_node_or_extreme(self):
        for key, value in (
            ("max_total_norm_node", 1),
            ("max_total_norm_node", 12),
            ("min_total_z_node", -1),
            ("min_total_z_node", True),
            ("min_total_z_mm", 4000),
            ("max_total_norm_mm", math.nan),
            ("max_total_norm_mm", 5000.01),
        ):
            data = fixture()
            data[0]["frames"][2][key] = value
            with self.assertRaisesRegex(ValueError, "extreme"):
                sheet.render(data)

    def test_malformed_vectors(self):
        for row in ([0, 0], [0, 0, 0, 1], [0, math.inf, 1], [math.nan, 0, 0]):
            data = fixture()
            data[2]["displacements_m"][1][3] = row
            with self.assertRaisesRegex(ValueError, "nodal displacements"):
                sheet.render(data)
        data = fixture()
        data[2]["displacements_m"][1][3] = [6, 0, 0]
        with self.assertRaisesRegex(ValueError, "extreme"):
            sheet.render(data)

    def test_equal_extrema(self):
        data = fixture()
        data[0]["displacements_m"][0][2] = [0, 3, -4]
        data[0]["frames"][0]["max_total_norm_node"] = 2
        data[0]["frames"][0]["min_total_z_node"] = 2
        self.assertIn(b"Column", sheet.render(data))
