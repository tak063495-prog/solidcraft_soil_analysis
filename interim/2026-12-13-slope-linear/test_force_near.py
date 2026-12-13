import copy
import gzip
import json
import unittest

import numpy as np
from compare import load
from experiment import HERE
from force_branch import bordered, inside, predict
from force_gravity import PARENT, TARGET
from force_near_audit import summarize
from scipy.sparse import csr_matrix

DIRECTORY = HERE / "force-micro"


def traces():
    return {
        key: list(
            map(
                json.loads,
                gzip.decompress(
                    (DIRECTORY / (key + ".jsonl.gz")).read_bytes()
                ).splitlines(),
            )
        )
        for key in ("64", "256", "micro")
    }


class Controls(unittest.TestCase):
    def test_constrained_nonsymmetric(self):
        rng = np.random.default_rng(893)
        a = csr_matrix(rng.normal(size=(7, 7)) + 5 * np.eye(7))
        b, v, p = rng.normal(size=(3, 7))
        (x, dg), checks = bordered(a, b, v, p)
        matrix = np.block([[a.toarray(), p[:, None]], [v[None, :], np.zeros((1, 1))]])
        np.testing.assert_allclose(
            np.r_[x, dg], np.linalg.solve(matrix, np.r_[b, 0]), rtol=1e-12, atol=1e-14
        )
        self.assertTrue(checks[-1]["within_1e-10"])
        self.assertLessEqual(abs(v @ x), 1e-14)
        with self.assertRaisesRegex(ValueError, "singular"):
            bordered(a, b, v, p * 0)

    def test_extrapolation_and_limits(self):
        x = np.array([0.001])
        y, g = predict([(1, x, PARENT), (3, 2 * x, TARGET)], 4)
        self.assertAlmostEqual(y[0], 0.0025)
        self.assertTrue(inside(y, g))
        self.assertFalse(inside(y, 1.0))
        self.assertFalse(inside(100 * y, g))
        with self.assertRaisesRegex(ValueError, "repeated"):
            predict([(1, x, PARENT), (1, x, TARGET)], 2)

    def test_frozen_controls(self):
        records = traces()
        build = {"binary": records["micro"][0]["binary"]}
        info = summarize(records, build)
        self.assertEqual(info, load(DIRECTORY / "summary.json"))
        self.assertEqual(sum(row["last_ratio"] <= 1e-8 for row in info["fixed"]), 4)
        self.assertTrue(
            all(row["reason"] == "iteration_limit" for row in info["fixed"])
        )
        self.assertEqual(
            [row["reason"] for row in info["controls"]], ["no_decrease"] * 2
        )
        for key, kind, field, value in (
            ("64", "line", "alpha", 0.01),
            ("256", "newton", "ratio", 0),
            ("micro", "fixed", "transverse", 0),
            ("micro", "axis", "v", "bad"),
            ("64", "outcome", "accepted", True),
        ):
            with self.subTest(key=key, kind=kind):
                bad = copy.deepcopy(records)
                next(row for row in bad[key] if row["kind"] == kind)[field] = value
                with self.assertRaises(ValueError):
                    summarize(bad, build)
        broken = copy.deepcopy(records)
        next(r for r in broken["64"] if r["kind"] == "newton")["checks"][0][
            "within_1e-10"
        ] = False
        with self.assertRaisesRegex(ValueError, "bounds"):
            summarize(broken, build)


if __name__ == "__main__":
    unittest.main()
