import json
import unittest

import numpy as np

from return_direction import HERE, measure, split


class ObservedPathTest(unittest.TestCase):
    def test_distinct_windows_replay(self):
        from return_path import P7, P21, sha, first_difference

        a = json.loads((HERE / "return-256.json").read_text())
        self.assertFalse(a["original_stage_and_verdict_match"])
        self.assertEqual(
            a["source_sha256"], sha(P21 / "c01/original/return-point-differences.npz")
        )
        reference = json.loads((P7 / "c01/original256/result.json").read_text())
        self.assertEqual([row["prior"] for row in a["stages"]], reference["stages"])
        self.assertEqual(
            a["actual_trials"], sum(row["actual"]["attempts"] for row in a["stages"])
        )
        self.assertEqual(
            a["prior_trials"], sum(row["prior"]["attempts"] for row in a["stages"])
        )
        self.assertEqual((a["actual_trials"], a["prior_trials"]), (4017, 4023))
        self.assertIsNone(a["stages"][1]["first_acceptance_difference"])
        self.assertEqual(
            a["stages"][2]["first_acceptance_difference"],
            dict(attempt=214, replay=False, prior=True),
        )
        self.assertEqual(
            first_difference([True], [True, False]),
            dict(attempt=2, replay=None, prior=False),
        )
        self.assertEqual(a["common_grid_differences"]["contact_status"], 0)
        for k in ("plastic_slip_native_m", "accumulated_native_m"):
            self.assertGreater(a["common_grid_differences"][k], 1e-10)

    def test_reintegrate_observed_recontact(self):
        from return_path import ref, LEFT, RIGHT
        from types import SimpleNamespace

        w = json.loads((HERE / "return-256.json").read_text())["window"]
        self.assertEqual((w[0]["t"], w[-1]["t"]), (LEFT, RIGHT))
        self.assertEqual([r["endpoint"] for r in w], [i % 2 == 0 for i in range(21)])
        self.assertEqual([r["status"] for r in w], ["open"] * 4 + ["slip"] * 17)
        law = SimpleNamespace(
            normal=np.array([[0.0, 0.0, 1.0]]),
            kn=np.array([1e6]),
            kt=np.array([2e5]),
            mu=np.array([0.3]),
        )
        for left, right in zip(w, w[1:]):
            self.assertLess(left["t"], right["t"])
            j0, j1 = [np.array([row["jump_m"]]) for row in [left, right]]
            self.assertLess(np.linalg.norm(j1 - j0), 5e-5)
            q, flow, status = ref.project(
                law, j0, np.array([left["traction_kpa"]]), j1[:, None, :], np.array([8])
            )
            np.testing.assert_allclose(
                q[0, 0], right["traction_kpa"], atol=1e-13, rtol=0
            )
            delta = np.subtract(right["slip_m"], left["slip_m"])
            np.testing.assert_allclose(flow[0, 0], delta, atol=1e-18, rtol=0)
            self.assertEqual(status[0, 0], 0 if right["status"] == "open" else 2)
            self.assertLessEqual(
                np.linalg.norm(delta),
                right["accumulated_m"] - left["accumulated_m"] + 5e-18,
            )
        x = np.diff([row["slip_m"] for row in w], axis=0)[3:]
        angle = np.degrees(np.arctan2(-x[:, 1], -x[:, 0]))
        self.assertTrue((np.diff(angle) < 0).all())
        self.assertAlmostEqual(angle[0], 31.35199891, places=7)
        self.assertAlmostEqual(angle[-1], 31.26622571, places=7)


class DirectionTest(unittest.TestCase):
    def test_rotations_and_reversal(self):
        rng = np.random.default_rng(1212)
        for _ in range(40):
            x = rng.normal(size=(3, 3))
            a = np.linalg.norm(x, axis=1) + rng.random(3)
            r, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            u, e, terms = split(x, a)
            v, f, transformed = split(x[::-1] @ r, a[::-1])
            np.testing.assert_allclose(v, u[::-1] @ r, atol=1e-14)
            np.testing.assert_allclose(f, e[::-1], atol=1e-14)
            for key in terms:
                np.testing.assert_allclose(
                    transformed[key], -terms[key][::-1] @ r, atol=1e-14
                )

    def test_identical_directions_and_lengths(self):
        x = np.array([[1.0, 0, 0], [2.0, 0, 0], [4.0, 0, 0]])
        _, _, terms = split(x, x[:, 0])
        np.testing.assert_array_equal(terms["arc"], -np.diff(x, axis=0))
        np.testing.assert_array_equal(terms["direction"], 0.0)
        _, _, terms = split(np.eye(3), np.ones(3))
        np.testing.assert_array_equal(terms["arc"], 0.0)
        np.testing.assert_array_equal(terms["direction"], -np.diff(np.eye(3), axis=0))
        for xx, aa in [(x, np.ones(3)), (x * 0, np.ones(3)), (x, np.full(3, np.nan))]:
            with self.assertRaises(ValueError):
                split(xx, aa)

    def test_saved_reversal(self):
        item = measure()
        saved = json.loads((HERE / "return-direction.json").read_text())
        self.assertEqual(item["source_sha256"], saved["source_sha256"])
        pairs = item["algebraic_endpoint_dot_m2"]
        self.assertLess(pairs["arc_only"], 0.0)
        self.assertGreater(pairs["direction_only"], 0.0)
        self.assertLess(pairs["without_direction"], 0.0)
        for section in ("algebraic_endpoint_dot_m2", "symmetric_change_m2"):
            for key, value in item[section].items():
                np.testing.assert_allclose(
                    value, saved[section][key], rtol=1e-8, atol=1e-31
                )


if __name__ == "__main__":
    unittest.main()
