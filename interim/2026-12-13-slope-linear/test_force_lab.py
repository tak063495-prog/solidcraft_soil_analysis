import unittest
from unittest.mock import patch

import numpy as np
from force_curve import constrained, correct, transverse
from force_predictor import follow, projected
from force_session import decode
from late_linear import DIM
from scipy.sparse import csr_matrix


class Affine:
    def __init__(self, a, b, block=False):
        self.a = a
        self.b = b
        self.count = 0
        self.block = block

    def sample(self, x, tangent=False):
        r = self.b - self.a @ x
        i = self.count
        self.count += 1
        blocked = self.block and i > 0
        row = {
            "id": i,
            "force": None if blocked else float(np.linalg.norm(r)),
            "shortage": int(blocked),
            "scale_kn": 1.0,
        }
        return row, self.a if tangent else None, None if blocked else r


class PredictorTests(unittest.TestCase):
    def setUp(self):
        self.a = csr_matrix([[0.0, -10.0], [1e-3, 0.0]])
        self.b = np.array([1e-2, 1e-5])
        self.v = np.array([1.0, 0.0])
        self.u = np.array([0.0, 1.0])

    def test_projected_system_is_not_full(self):
        report, d = projected(self.a, self.b)
        self.assertEqual(report["status"], "predictor")
        self.assertLess(report["projected_error"], 1e-10)
        self.assertGreater(report["original_error"], 1e-5)
        np.testing.assert_allclose(d, [0, -1e-3], atol=1e-15)

    def test_only_singular_direction(self):
        report, d = projected(self.a, self.u)
        self.assertIsNone(d)
        self.assertEqual(report["status"], "only_along")

    @patch("force_predictor.DIM", 2)
    def test_projection_does_not_award_acceptance(self):
        records = []
        result, x, r = follow(Affine(self.a, self.b), records.append)
        self.assertEqual(result, "only_along")
        self.assertGreater(r, 1e-8)
        np.testing.assert_allclose(x, [0, -1e-3], atol=1e-15)

    @patch("force_predictor.DIM", 2)
    def test_partition_shortage(self):
        records = []
        result, x, _ = follow(Affine(self.a, self.b, True), records.append)
        self.assertEqual(result, "no_decrease")
        self.assertTrue(np.all(x == 0))
        self.assertEqual(len([r for r in records if r.get("take") is False]), 15)

    def test_bordered_elimination_matches_dense(self):
        v = np.array([0.8, 0.6])
        u = np.array([-0.6, 0.8])
        d, w, fields = constrained(self.a, self.b, v, u)
        matrix = np.block(
            [[self.a.toarray(), u[:, None]], [v[None, :], np.zeros((1, 1))]]
        )
        direct = np.linalg.solve(matrix, [*self.b, 0])
        np.testing.assert_allclose(d, direct[:2], atol=1e-14)
        self.assertAlmostEqual(fields["remaining_kn"], direct[2])
        self.assertAlmostEqual(v @ w, 1)
        self.assertAlmostEqual(v @ d, 0)
        np.testing.assert_allclose(self.a @ w, u * fields["stiffness_kn_m"], atol=1e-14)

    def test_singular_constraint(self):
        with self.assertRaisesRegex(ValueError, "constraint"):
            constrained(self.a, self.b, self.v, self.v)

    def test_scalar_sign_and_balance(self):
        for h, sign in [(0.001, 1), (-0.001, 1), (0.004, -1)]:
            start = np.zeros(2)
            status, offset, _, row = correct(
                Affine(self.a, np.array([0.01, 2e-6])),
                start,
                h * self.v,
                h,
                self.v,
                self.u,
                lambda row: None,
            )
            self.assertEqual(status, "balanced_transverse")
            self.assertAlmostEqual(offset @ self.v, h)
            self.assertEqual(np.sign(row["along_kn"]), sign)
            self.assertGreater(row["force"], 1e-8)
            self.assertLess(row["transverse"], 1e-10)

    def test_no_automatic_success(self):
        status, _, _, _ = correct(
            Affine(self.a, self.b),
            np.zeros(2),
            np.array([0.0, 0.0]),
            0.0,
            self.v,
            self.u,
            lambda r: None,
        )
        self.assertEqual(status, "balanced_transverse")
        np.testing.assert_allclose(transverse(self.u, self.u), 0)

    def test_wrong_displacement(self):
        with self.assertRaisesRegex(ValueError, "drift"):
            correct(None, np.zeros(2), self.v, 0, self.v, self.u, lambda r: None)


class ProtocolTests(unittest.TestCase):
    def setUp(self):
        self.raw = np.ones(DIM, dtype="<f8").tobytes()
        self.event = {
            "kind": "response",
            "id": 0,
            "tangent": False,
            "scale_kn": 1,
            "shortage": 0,
            "force": np.sqrt(DIM),
        }

    def test_raw_round_trip(self):
        a, b = decode(self.event, self.raw, 0, False, 1)
        self.assertIsNone(a)
        self.assertTrue(np.all(b == 1))

    def test_response_integrity(self):
        for key, value in [
            ("kind", "other"),
            ("id", 2),
            ("tangent", True),
            ("force", 0),
            ("shortage", 1),
            ("scale_kn", 2),
        ]:
            with self.assertRaises(ValueError):
                decode(self.event | {key: value}, self.raw, 0, False, 1)
        with self.assertRaisesRegex(ValueError, "truncated"):
            decode(self.event, self.raw[:-1], 0, False, 1)

    def test_shortage_has_no_payload(self):
        row = self.event | {"force": None, "shortage": 2}
        self.assertEqual(decode(row, b"", 0, False, 1), (None, None))
        with self.assertRaises(ValueError):
            decode(row, self.raw, 0, False, 1)


class LoadTests(unittest.TestCase):
    def test_gravity_sign_and_scaling(self):
        from force_gravity import PARENT, TARGET, corrected_force

        holding = np.array([15.0, -20.0])
        b = -(TARGET - PARENT) * holding
        residual, force = corrected_force(b, holding, 25.0, PARENT)
        np.testing.assert_allclose(residual, 0)
        self.assertEqual(force, 0.0)
        self.assertAlmostEqual(
            corrected_force(b, holding, 25.0, TARGET)[1], (TARGET - PARENT) / TARGET
        )
        with self.assertRaisesRegex(ValueError, "gravity"):
            corrected_force(b, holding, 25.0, 0.0)

    def test_direct_integer_audit(self):
        from force_fraction import linear

        a = csr_matrix([[2.0, 1.0], [0.0, 4.0]])
        b = np.array([1.0, -3.0])
        d, rows = linear(a, b)
        self.assertTrue(rows[-1]["within_1e-10"])
        np.testing.assert_array_equal(a @ d, b)

    def test_rejected_and_shortened(self):
        import gzip
        import json

        from experiment import HERE
        from force_fraction_audit import summarize

        for label, fraction in (("half", 0.5), ("quarter", 0.25)):
            with gzip.open(HERE / "force-path" / (label + ".jsonl.gz")) as f:
                rows = [json.loads(r) for r in f]
            values = [r for r in rows if r["kind"] == "response"]
            result = summarize(rows, values, fraction)
            self.assertLessEqual(result["maximum_linear"], 1e-10)
            if label == "half":
                self.assertEqual(result["reason"], "no_decrease")
            else:
                self.assertEqual(result["reason"], "linear_limit")
            rows[-3]["progress"] = 1.0
            with self.assertRaisesRegex(ValueError, "outcome"):
                summarize(rows, values, fraction)

    def test_pilot_cannot_accept_uphill_move(self):
        import gzip
        import json

        from experiment import HERE
        from force_report import check_pilot

        with gzip.open(HERE / "force-path" / "pilot.jsonl.gz") as f:
            rows = [json.loads(r) for r in f]
        values = [r for r in rows if r["kind"] == "response"]
        self.assertEqual(len(check_pilot(rows, values)), 5)
        next(r for r in rows if r["kind"] == "candidate" and not r["take"])["take"] = (
            True
        )
        with self.assertRaisesRegex(ValueError, "decision"):
            check_pilot(rows, values)
