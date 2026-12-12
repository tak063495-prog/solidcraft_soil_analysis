"""Recompute both sets of forecasts and check every archived output."""

import hashlib
import json
import unittest
import numpy as np
import band
import holdout
import alternate


def equal(actual, reference):
    if type(actual) is not type(reference):
        raise ValueError("type changed")
    if isinstance(actual, dict):
        if actual.keys() != reference.keys():
            raise ValueError("missing or extra fields")
        for name in reference:
            equal(actual[name], reference[name])
    elif isinstance(actual, list):
        for x, y in zip(actual, reference, strict=True):
            equal(x, y)
    elif isinstance(actual, float):
        # A repeat on the same build is expected to match. Allow small differences
        # for BLAS summation order but compare all classification decisions exactly.
        if not np.isfinite(actual) or not np.isclose(
            actual, reference, rtol=2e-8, atol=5e-9
        ):
            raise ValueError("numeric mismatch")
    elif actual != reference:
        raise ValueError("decision changed")


class PredictionTests(unittest.TestCase):
    def test_inputs(self):
        for path, expected in [
            (
                holdout.TRACE,
                "182d980c0c1b0e2eece08f16e0d4ac1a6b23e3760a1a01b9fd20735ad8c42e25",
            ),
            (
                band.P21 / "c01/original/pretrial.jsonl.gz",
                "40348fa4620c93bd9ec147fe29fb87a0f7836df12520196209f96d4cdb1bc376",
            ),
        ]:
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), expected)

    def test_band9(self):
        rows = band.records(band.HERE / "forecasts.jsonl.gz")
        equal(band.predict(), rows)
        score = band.score(rows)
        self.assertEqual(score, json.loads((band.HERE / "score.json").read_text()))
        self.assertEqual((score["exact"], score["rejected_exact"]), (101, 15))
        for row in rows:
            if row["attempt"] in (648, 651):
                a, b, c, d, total = np.array(row["point0"])
                np.testing.assert_allclose(a + b + c + d, total, rtol=0, atol=1e-10)
                self.assertLess(max(abs(a)), 1.0)
                self.assertGreater(total[0], 1.0)

    def test_parent_only(self):
        rows = band.records(band.HERE / "parent-only.jsonl.gz")
        equal(holdout.predict(), rows)
        score = holdout.score(rows)
        self.assertEqual(
            {str(k): v for k, v in score.items()},
            json.loads((band.HERE / "independent-score.json").read_text()),
        )
        for b, n, r in [(9, 101, 15), (10, 346, 3)]:
            self.assertEqual((score[b]["count"], score[b]["rejected"]), (n, r))
            for key in (
                "slip_verdict_errors",
                "work_verdict_errors",
                "false_positive",
                "false_negative",
            ):
                self.assertEqual(score[b][key], [])
        (event,) = score[10]["events"]
        self.assertEqual(event["attempt"], 847)
        x, y = event["event"]
        self.assertEqual((x[1], y[1]), (19, 19))
        self.assertLess(abs(x[0] - y[0]), 1e-10)

    def test_alternate(self):
        rows = alternate.calculate()
        equal(rows, json.loads((band.HERE / "alternate.json").read_text()))
        for row in rows:
            self.assertLess(row["forecast_error_nm"], 0.006)
            self.assertLess(row["maximum_traction_error_kpa"], 4e-11)
            source = row["contributions_nm"][26]
            self.assertGreater(source["rotation"], 3 * source["capacity"])
            self.assertAlmostEqual(
                sum(s["total"] for s in row["contributions_nm"]),
                np.linalg.norm(row["observed_nm"]),
                delta=row["equilibrium_residual_nm"] + 1e-10,
            )

    def test_reject_modified_records(self):
        row = band.records(band.HERE / "parent-only.jsonl.gz")[0]
        for edit in (
            dict(reject=0),
            dict(reject=not row["reject"]),
            dict(slip=float("nan")),
            dict(work=row["work"] + 1),
            dict(other=1),
        ):
            with self.assertRaises(ValueError):
                equal(dict(row, **edit), row)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("requires normal Python")
    unittest.main()
