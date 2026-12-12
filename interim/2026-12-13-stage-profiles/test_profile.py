import copy
import csv
import hashlib
import io
import json
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from stage_profile import export_data, generate, line, locate, profile, review


def setup(high=False, split=False):
    xyz = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
    cells = [[0, 1, 2, 3]]
    regions = [1]
    if high:
        xyz.extend(
            [
                [0.5, 0, 0],
                [0.5, 0.5, 0],
                [0, 0.5, 0],
                [0, 0, 0.5],
                [0.5, 0, 0.5],
                [0, 0.5, 0.5],
            ]
        )
        cells[0].extend(range(4, 10))
    elif split:
        xyz.extend(copy.deepcopy(xyz[:3]))
        xyz.append([0, 0, -1])
        cells.append([4, 6, 5, 7])
        regions.append(2)
    mesh = {
        "nodes": xyz,
        "axis": "z_up",
        "units": "m-kN-kPa",
        "region_ids": regions,
        "tetrahedra10" if high else "tetrahedra": cells,
    }
    values = [
        [
            2 * x - 4 * y + z,
            3 * x + 5 * y,
            x * x + 2 * x * y - 4 * y * z + 2 * z * z if high else x - y - 2 * z,
        ]
        for x, y, z in xyz
    ]
    if split:
        for v in values[4:]:
            v[2] += 1
    frame = {
        "name": "</script><script>alert(0)</script>",
        "cells": [[88, r] for r in regions],
        "total": values,
        "u": (np.array(values) * 0.5).tolist(),
        "increment": (np.array(values) * 0.25).tolist(),
    }
    return mesh, {
        "source": "a" * 64,
        "mesh": "b" * 64,
        "xyz": xyz,
        "cells": cells,
        "frames": [frame],
    }


class Tests(unittest.TestCase):
    def test_published_profiles(self):
        proofs = review.read(Path(__file__).with_name("profiles.json"))
        self.assertEqual(
            set(proofs), {"lower", "upper", "bottom", "top", "wet", "seep", "diagonal"}
        )
        measured = [p["verified"] for p in proofs.values()]
        self.assertEqual(sum(p["frames"] for p in measured), 41)
        self.assertEqual(sum(p["rows"]["active"] for p in measured), 1568)
        self.assertEqual(sum(p["values"] for p in measured), 14112)
        self.assertLess(max(p["max_abs_mm"] for p in measured), 1.1e-14)
        self.assertEqual(proofs["upper"]["verified"]["rows"]["inactive"], 41)
        self.assertEqual(proofs["seep"]["verified"]["rows"]["outside"], 72)
        for name, tag, frames, region in [
            ("lower", "excavation", 4, 1),
            ("top", "wet", 7, 2),
        ]:
            manifest = proofs[name]["manifest"]
            html = ROOT / "docs" / f"stage-profile-{tag}.html"
            result = review.payload(html)
            self.assertEqual(result["source"], manifest["result_sha256"])
            self.assertEqual(result["region"], region)
            self.assertEqual(len(result["stations"]), 41)
            self.assertEqual(len(result["frames"]), frames)
            files = export_data(result)
            self.assertEqual(
                files["index.html"].decode(), html.read_text(encoding="utf-8")
            )
            self.assertEqual(
                {n: hashlib.sha256(data).hexdigest() for n, data in files.items()},
                manifest["files_sha256"],
            )
            for frame in result["frames"]:
                self.assertEqual(len(frame["rows"]), 41)
                self.assertTrue(
                    all(r[0] == "active" and r[2] == region for r in frame["rows"])
                )
            self.assertAlmostEqual(
                result["frames"][3 if region == 1 else 2]["rows"][20][5],
                18.6319730808 if region == 1 else 11.6101145281,
                9,
            )

    def test_linear_and_quadratic(self):
        for high in (False, True):
            mesh, source = setup(high)
            p = profile(
                mesh, source, start=[0.1, 0.1, 0.65], end=[0.3, 0.35, 0.02], segments=13
            )
            for point, row in zip(p["stations"], p["frames"][0]["rows"], strict=True):
                _, x, y, z = point
                expected = np.array(
                    [
                        2 * x - 4 * y + z,
                        3 * x + 5 * y,
                        x * x + 2 * x * y - 4 * y * z + 2 * z * z
                        if high
                        else x - y - 2 * z,
                    ]
                )
                self.assertEqual(row[:3], ["active", 0, 1])
                np.testing.assert_allclose(
                    row[3:],
                    np.concatenate((expected / 2, expected, expected / 4)),
                    rtol=1e-14,
                    atol=1e-14,
                )

    def test_all_edges(self):
        m, s = setup(True)
        for i in range(4, 10):
            p = profile(m, s, start=s["xyz"][i], end=[0.25, 0.25, 0.25], segments=1)
            self.assertEqual(p["frames"][0]["rows"][0][6:9], s["frames"][0]["total"][i])

    def test_nonzero_origin_and_reverse(self):
        m, _ = setup()
        a = [[0.25, 0.25, i / 8] for i in range(4, -1, -1)]
        for offset in [0, 10**6]:
            mesh = copy.deepcopy(m)
            mesh["nodes"] = (np.array(mesh["nodes"]) + offset).tolist()
            hits = locate(mesh, np.array(a) + offset)
            self.assertTrue(all(len(h) == 1 for h in hits))
            self.assertEqual(hits[-1][0][2], {0: 0.5, 1: 0.25, 2: 0.25})

    def test_ambiguous_interface(self):
        m, s = setup(split=True)
        with self.assertRaisesRegex(ValueError, "ambiguous station"):
            profile(m, s, start=[0, 0, 0], end=[1, 0, 0], segments=4)
        with self.assertRaisesRegex(ValueError, "unknown region"):
            profile(m, s, start=[0, 0, 0], end=[1, 0, 0], segments=4, region=3)

    def test_two_sides(self):
        m, s = setup(split=True)
        results = [
            profile(m, s, start=[0, 0, 0], end=[1, 0, 0], segments=4, region=i)
            for i in [1, 2]
        ]
        a, b = (t["frames"][0]["rows"] for t in results)
        self.assertEqual([r[8] - l[8] for l, r in zip(a, b, strict=True)], [1] * 5)

    def test_conforming_interface_and_deactivation(self):
        m, s = setup(split=True)
        m["tetrahedra"][1] = [0, 2, 1, 7]
        s["frames"].append(copy.deepcopy(s["frames"][0]))
        s["frames"][1]["cells"][0] = None
        a, b = profile(m, s, start=[0, 0, 0], end=[1, 0, 0], segments=8)["frames"]
        for x, y in zip(a["rows"], b["rows"], strict=True):
            self.assertEqual(x[1:3], [0, 1])
            self.assertEqual(y[1:3], [1, 2])
            self.assertEqual(x[3:], y[3:])

    def test_inactive_and_outside(self):
        m, s = setup()
        s["frames"].append(copy.deepcopy(s["frames"][0]))
        s["frames"][1]["cells"] = [None]
        model = profile(m, s, start=[0, 0, 0], end=[0, 0, 2], segments=4)
        a, b = model["frames"]
        self.assertEqual([r[0] for r in a["rows"]], ["active"] * 3 + ["outside"] * 2)
        self.assertEqual([r[0] for r in b["rows"]], ["inactive"] * 3 + ["outside"] * 2)
        result = export_data(model)
        rows = list(csv.reader(io.StringIO(result["profile.csv"].decode())))
        self.assertEqual(len(rows), 11)
        self.assertTrue(all(r[7:] == [""] * 11 for r in rows[4:]))
        self.assertNotIn(b"alert(0)", result["profile.csv"])
        self.assertNotIn(b"</script><script>alert", result["index.html"])
        with TemporaryDirectory() as tmp:
            p = Path(tmp) / "profile.html"
            p.write_bytes(result["index.html"])
            self.assertEqual(review.payload(p), model)

    def test_invalid_geometry(self):
        m, _ = setup(True)
        m["nodes"][4][2] = 0.01
        with self.assertRaisesRegex(ValueError, "curved"):
            locate(m, np.array([[0.0, 0, 0], [1.0, 0, 0]]))
        m, _ = setup()
        m["nodes"][3][2] = 0
        with self.assertRaisesRegex(ValueError, "degenerate"):
            locate(m, np.array([[0.0, 0, 0], [1.0, 0, 0]]))

    def test_bad_lines(self):
        for end, n in [
            ([0, 0, 0], 10),
            ([1, 1, 1], False),
            ([1, 1, 1], 4097),
            ([1, 1, 1], 0),
            ([1, 1], 3),
            ([np.nan, 0, 1], 3),
            ([np.inf, 1, 1], 3),
        ]:
            with self.assertRaises(ValueError):
                line([0, 0, 0], end, n)
        with self.assertRaisesRegex(ValueError, "no stations"):
            profile(*setup(), start=[2, 2, 2], end=[9, 9, 9], segments=10)

    def test_directory_protection(self):
        with TemporaryDirectory() as t:
            with self.assertRaisesRegex(ValueError, "new output"):
                generate(Path(t), Path(t), {})
            (Path(t) / "profile.json").write_text(
                json.dumps({"schema": "unrecognized"})
            )
            with self.assertRaisesRegex(ValueError, "manifest"):
                generate(Path(t), Path(t))

    def test_nonfinite_and_wrong_region(self):
        m, s = setup()
        s["frames"][0]["u"][1][1] = float("inf")
        with self.assertRaisesRegex(ValueError, "non-finite"):
            profile(m, s, start=[0, 0, 0], end=[1, 0, 0], segments=5)
        s["frames"][0]["cells"][0][1] = 77
        with self.assertRaisesRegex(ValueError, "active region"):
            profile(m, s, start=[0, 0, 0], end=[1, 0, 0], segments=5)


if __name__ == "__main__":
    unittest.main()
