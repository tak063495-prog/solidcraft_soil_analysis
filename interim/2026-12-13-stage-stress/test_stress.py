import copy
import csv
import hashlib
import io
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from stage_stress import (
    HEADER,
    files,
    generate,
    indices,
    invariants,
    match,
    point_layout,
    pressures,
    review,
)

HERE = Path(__file__).parent


class Stress(unittest.TestCase):
    def test_isotropic_and_negative_pressure(self):
        for k in [100.0, -37.0, 0.0, 1e11]:
            result = invariants([[k, k, k, 0, 0, 0]])[0]
            np.testing.assert_array_equal(result, [k, 0, k, k, k])

    def test_uniaxial_and_pure_shear(self):
        for sign in (1, -1):
            for i in (0, 1, 2):
                a = [0.0] * 6
                a[i] = sign * 36
                expected = sorted(a[:3], reverse=True)
                np.testing.assert_allclose(
                    invariants([a])[0], [12 * sign, 36, *expected]
                )
                a = [0.0] * 6
                a[3 + i] = sign * 10
                np.testing.assert_allclose(
                    invariants([a])[0], [0, 10 * 3**0.5, 10, 0, -10], atol=1e-14
                )

    def test_rotated_stresses_and_water_shift(self):
        q, _ = np.linalg.qr([[1.0, 2, 7], [2, 9, 0], [4, 1, 5]])
        a = q @ np.diag([110, 80, -10]) @ q.T

        def six(m):
            return [m[0, 0], m[1, 1], m[2, 2], m[0, 1], m[1, 2], m[0, 2]]

        x, y = invariants([six(a), six(a + 77 * np.eye(3))])
        np.testing.assert_allclose(
            x, [60, (1.5 * (50**2 + 20**2 + 70**2)) ** 0.5, 110, 80, -10], rtol=1e-13
        )
        np.testing.assert_allclose(y - x, [77, 0, 77, 77, 77], atol=1e-12)

    def test_small_deviator(self):
        x = invariants([[1e9, 1e9, 1e9, 1e-7, 0, 0]])[0]
        self.assertAlmostEqual(x[1], 3**0.5 * 1e-7, 20)

    def test_reject_malformed(self):
        for bad in [[1, 1], [[1] * 5], [[0, 1, 2, 3, 4, np.nan]], [[np.inf] * 6]]:
            with self.assertRaises(ValueError):
                invariants(bad)

    def test_water_precedence(self):
        positions = np.array([[0.0, 0, 1], [2, 3, 2], [0, 0, 3], [0, 0, 0]])
        init = {"water_level_m": 2, "water_unit_weight_kn_m3": 10}
        body = np.array([False, False, False, True])
        for state, expected in [
            ({}, [10, 0, 0, 0]),
            ({"hydrostatic_water_level_m": None}, [0] * 4),
            ({"hydrostatic_water_level_m": 3}, [20, 10, 0, 0]),
            (
                {"hydrostatic_water_level_m": 3, "pore_pressure_kpa": [11, 12, 13, 0]},
                [11, 12, 13, 0],
            ),
        ]:
            np.testing.assert_array_equal(
                pressures(state, init, positions, body), expected
            )
        for bad in ([11, 12, 13, 1], [11, 12, 13], [11, 12, np.nan, 0]):
            with self.assertRaises(ValueError):
                pressures({"pore_pressure_kpa": bad}, init, positions, body)

    def test_layout(self):
        points = [
            {
                "element_index": i,
                "local_index": 0,
                "position_m": [1.0, 1, 1],
                "weight_m3": 1,
            }
            for i in range(2)
        ]
        run = {
            "schema": "soil-fem-stage-result/13",
            "case": {"joint_system": {"structure_bodies": ["wall"]}},
            "integration_points": points,
        }
        mesh = {
            "tetrahedra": [[1, 2, 3, 4], [1, 2, 4, 5]],
            "region_ids": [4, 8],
            "regions": [{"id": 4, "body": "wall"}, {"id": 8, "body": "sand"}],
        }
        data, owners, excluded = point_layout(run, mesh, None)
        self.assertEqual([p[0] for p in data], [1])
        self.assertEqual(owners.tolist(), [0, 1])
        self.assertEqual(excluded.tolist(), [True, False])
        for key, value in [
            ("weight_m3", 0),
            ("local_index", 2),
            ("element_index", -1),
            ("position_m", [1, 2]),
        ]:
            other = copy.deepcopy(run)
            other["integration_points"][0][key] = value
            with self.assertRaises(ValueError):
                point_layout(other, mesh, None)
        with self.assertRaises(ValueError):
            point_layout(run, mesh, 4)

    def test_mismatch(self):
        for a, b in [([1, 2], [2, 1]), ([1, 2], [1]), ([np.nan], [np.nan])]:
            with self.assertRaises(ValueError):
                match(a, b, "values")
        for a in ([1.0, 2.0], [2, 1], [1]):
            with self.assertRaises(ValueError):
                indices(a, [1, 2], "ids")

    def test_inactive_records_and_labels(self):
        data = {
            "points": [[2, 1, 0, 9, 1.0, 2.0, 3.0, 0.5]],
            "frames": [{"name": "</script><script>bad()", "values": [None]}],
        }
        result = files(data)
        header, row = csv.reader(io.StringIO(result["stress.csv"].decode()))
        self.assertEqual(header, HEADER)
        self.assertEqual(row[9:], ["0"] + [""] * 16)
        self.assertNotIn(b"</script><script>bad()", result["index.html"])
        self.assertNotIn(b"bad()", result["stress.csv"])
        with (
            TemporaryDirectory() as temp,
            self.assertRaisesRegex(ValueError, "new output"),
        ):
            generate(Path(temp), Path(temp))

    def test_retained(self):
        proof = review.read(HERE / "checked.json")
        mcc = review.read(HERE / "mcc-checked.json")
        self.assertEqual(
            (mcc["frames"], mcc["points"], mcc["active"], mcc["inactive"]),
            (7, 1296, 9072, 0),
        )
        self.assertLess(max(mcc["maximum_absolute_error_kpa"].values()), 3.7e-13)
        self.assertNotEqual(
            mcc["manifest"]["result_sha256"], proof["dry"]["manifest"]["result_sha256"]
        )
        primary = [v for k, v in proof.items() if k != "layer"]
        self.assertEqual(sum(m["frames"] for m in primary), 37)
        self.assertEqual(sum(m["active"] for m in primary), 24232)
        self.assertEqual(sum(m["inactive"] for m in primary), 124)
        self.assertEqual(proof["SeepageReset"]["affine_darcy_samples"], 2268)
        self.assertEqual(
            proof["layer"]["manifest"]["result_sha256"],
            proof["excavation"]["manifest"]["result_sha256"],
        )
        for m in proof.values():
            self.assertLess(max(m["maximum_absolute_error_kpa"].values()), 1.1e-11)
        for key, title in [("excavation", "excavation"), ("SeepageReset", "water")]:
            path = ROOT / "docs" / f"stage-stress-{title}.html"
            model = review.payload(path)
            checked = proof[key]
            self.assertEqual(model["source"], checked["manifest"]["result_sha256"])
            exported = files(model)
            self.assertEqual(
                exported["index.html"].decode(), path.read_text(encoding="utf-8")
            )
            self.assertEqual(
                {n: hashlib.sha256(b).hexdigest() for n, b in exported.items()},
                checked["manifest"]["files_sha256"],
            )
            self.assertEqual(
                sum(row is not None for f in model["frames"] for row in f["values"]),
                checked["active"],
            )
            if key == "SeepageReset":
                history = [f["values"][249] for f in model["frames"]]
                self.assertEqual(history[0][3], 0)
                self.assertAlmostEqual(history[1][3], 19.940317, 6)
                self.assertAlmostEqual(history[-1][3], 0.873283, 6)
                self.assertLess(history[3][8], 0)
                self.assertGreater(history[3][9], 0)


if __name__ == "__main__":
    unittest.main()
