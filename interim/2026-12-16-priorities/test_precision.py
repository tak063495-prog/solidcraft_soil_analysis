"""Regression and adversarial checks independent of the optimizer."""

import gzip
import json
import unittest

import numpy as np
import peak
from cell_grid import HERE, ROOT, build, ref
from common_grid import mass
from grid_compare import evaluate
from limit_proof import check, inspect, setup


def read(path):
    return json.loads(path.read_bytes())


class CellTests(unittest.TestCase):
    def test_sample(self):
        self.assertEqual(
            build("inward", 1, 0.125),
            tuple(
                read(ROOT / "examples" / file)
                for file in (
                    "nc-cell-t96-inward-mesh.json",
                    "ground-nc-cell.json",
                    "stages-nc-cell-inward.json",
                )
            ),
        )
        with self.assertRaises(ValueError):
            build("inward", 6, 0.125)

    def test_contact_split_and_quadratic_transfer(self):
        def polynomial(mesh):
            x, y, z = np.asarray(mesh["nodes"]).T
            q = x * x + 2 * y * z + z * z - x + 3 * y
            q[np.unique(ref.cells(mesh)[np.asarray(mesh["region_ids"]) == 2])] += 1
            return q[:, None]

        for layout in ("regular", "inward", "outward"):
            m, n = (build(layout, i, 0.125)[0] for i in (1, 2))
            u = evaluate(m, polynomial(m), n, nested=True)
            np.testing.assert_allclose(u, polynomial(n), rtol=0, atol=1e-13)

    def test_interior_max(self):
        # 1 - sum((lambda_i-1/4)^2), maximum at the centroid,
        # while the ten interpolation values are all <= 3/4.
        p = peak.P
        x = p[:, 1:] / 2
        u = np.zeros((1, 10, 3), object)
        u[0, :, 0] = [int(4 - (row @ row - 1)) for row in p]
        result = peak.max_norm(u, 4, x[None])
        self.assertEqual(result["min_nm"], 10**9)
        self.assertLessEqual(result["max_nm"], 10**9 + 2)
        np.testing.assert_allclose(result["sample_m"], [0.25, 0.25, 0.25])

    def test_partition(self):
        t = peak.P[peak.SUB, 1:] / 2
        vols = np.linalg.det(t[:, 1:] - t[:, :1])
        np.testing.assert_allclose(np.abs(vols), 1 / 8)
        self.assertEqual(np.min(peak.RESTRICT), 0)
        np.testing.assert_array_equal(peak.RESTRICT.sum(axis=2), 4)
        gram = mass()
        self.assertAlmostEqual(gram.sum(), 1)
        self.assertGreater(np.linalg.eigvalsh(gram).min(), 0)
        # Integral mean of x^4 on the unit reference tetrahedron.
        sq = (peak.P[:, 1] / 2) ** 2
        self.assertAlmostEqual(sq @ gram @ sq, 1 / 35)

    def test_archives(self):
        results = read(HERE / "nc-results.json")
        ov = read(HERE / "overlay.json")
        fine = results["reference"]
        base = results["layouts"]["previous"]
        chosen = results["layouts"]["inward-2"]
        self.assertEqual(
            ov["artifacts"], [chosen["runs"][1]["artifact"], fine["artifact"]]
        )
        for case in [
            fine,
            *(r for v in results["layouts"].values() for r in v["runs"]),
        ]:
            self.assertEqual(len(case["stages"]), 4)
            for s, f in zip(case["stages"], case["frames"], strict=True):
                self.assertEqual(s["accepted_progress"], 1)
                self.assertLessEqual(f["force"], 1e-10)
                self.assertGreater(f["min_j_bound"], 0)
        for j, entry in enumerate(ov["stages"]):
            self.assertLess(entry["max_nm"], chosen["peaks"][j]["min_nm"])
            self.assertLess(chosen["peaks"][j]["max_nm"], base["peaks"][j]["min_nm"])
            self.assertLess(entry["relative_l2"], chosen["volume"][j]["relative_l2"])
            self.assertGreaterEqual(
                entry["max_nm"] / 1e6, chosen["against_2592"][1][j]["max_mm"]
            )
            self.assertLess(
                chosen["against_2592"][1][j]["max_mm"],
                base["against_2592"][1][j]["max_mm"],
            )


class SlopeTests(unittest.TestCase):
    def witness(self, name):
        return json.loads(
            gzip.decompress((HERE / "proofs" / (name + ".json.gz")).read_bytes())
        )

    def test_factors(self):
        for n, k in [(0, 1500), (1, -1), (33, 1500), (1, 1300.25)]:
            with self.assertRaises(ValueError):
                setup(n, k)
        for group in ("static", "kinematic"):
            row = read(HERE / "griffiths.json")[group][0]
            self.assertEqual(row, inspect(HERE / "proofs" / row["file"]))

    def test_reject_stress(self):
        data = self.witness("stress-1-1349")
        data["denominator"] += 1
        with self.assertRaisesRegex(ValueError, "denominator"):
            check(data)
        data["denominator"] -= 1
        data["factor_milli"] = 1450
        with self.assertRaisesRegex(ValueError, "yield"):
            check(data)
        data["factor_milli"] = 1349
        data["free"][0] += 10**25
        with self.assertRaises(ValueError):
            check(data)

    def test_reject_velocity(self):
        data = self.witness("velocity-1-1750")
        data["factor_milli"] = 1350
        with self.assertRaises(ValueError):
            check(data)
        data["factor_milli"] = 1750
        data["velocity"] = [[0, 0] for _ in data["velocity"]]
        with self.assertRaisesRegex(ValueError, "work"):
            check(data)
        data["velocity"] = [[0, 1] for _ in data["velocity"]]
        with self.assertRaisesRegex(ValueError, "base"):
            check(data)
