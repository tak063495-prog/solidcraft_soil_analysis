"""Independent layers, including common spatial weights and interior extrema."""

import copy
import unittest

import numpy as np
from audit_level import HERE
from fine_envelope import bounds
from full_check import load_field
from full_envelope import assess, read, selective_report, setup
from full_peak import certify, check_witness, depth_pieces


class PeakTests(unittest.TestCase):
    def test_unsplit_interval_keeps_its_non_midpoint_control_exactly(self):
        a, b, c = 2**88 + 1, -(2**95 + 7), 17
        net = np.array([4 * a, 2 * (a + b), a + 2 * b + c, 2 * (b + c), 4 * c], object)[
            None, :, None
        ]
        ((whole, interval),) = depth_pieces(net, (3, 5), False)
        self.assertEqual(interval, (6, 10))
        self.assertEqual(whole.ravel().tolist(), [4 * a, 4 * b, 4 * c])
        left, right = depth_pieces(net, interval, True)
        self.assertEqual((left[1], right[1]), ((12, 16), (16, 20)))
        self.assertEqual(left[0][0, 2, 0], right[0][0, 0, 0])

    def test_peak_requires_two_different_interior_depths(self):
        # 9 - 16(s - 1/4)^2 and -9 + 16(t - 3/4)^2, in pm.
        net = np.zeros((1, 6, 6, 3, 2), dtype=object)
        net[0, 0, :, :, 0] = [32, 48, 0]
        net[0, 1, :, :, 0] = [0, -48, -32]
        low = np.array([0], object)
        upper = np.array([96**2 * 256], object)
        for mode in (False, True):
            peak = certify(net, low, upper, 10**12, selective=mode)
            self.assertEqual(
                (peak["nominal_floor_pm"], peak["nominal_ceil_pm"]), (18, 18)
            )
            wit = peak["witness"]
            self.assertEqual(wit["cells"], [0, 1])
            self.assertEqual(
                [4 * t for t in wit["parameters"]],
                [wit["denominator"], 3 * wit["denominator"]],
            )

    def test_cross_layer_pairs_and_same_cell_are_included(self):
        # Each half by itself is constant. The largest difference is cross-layer.
        net = np.zeros((1, 6, 6, 3, 2), dtype=object)
        net[:, :3, :, :, 0] = 11
        net[:, 3:, :, :, 0] = -13
        self.assertEqual(bounds(net[:, :3])[0], 0)
        self.assertEqual(bounds(net[:, 3:])[0], 0)
        self.assertEqual(bounds(net)[0], 24**2)
        # A shared quadratic translation varying in x and z must cancel.
        net += np.arange(6, dtype=object).reshape(1, 1, 6, 1, 1) * 2**80
        self.assertEqual(bounds(net)[0], 24**2)
        net[:] = 0
        net[0, 5, :, 1, 0] = 8
        self.assertEqual(bounds(net)[0], 64)
        # 16*t*(1-t) has maximum 4 at t=1/2. The original
        # coefficient bound 8 is twice this, using the full net.
        result = certify(
            net, np.array([0], object), np.array([64 * 256], object), 10**12
        )
        self.assertEqual(
            (result["nominal_floor_pm"], result["nominal_ceil_pm"]), (1, 1)
        )
        self.assertIsNotNone(result["witness"])

    def test_no_budget_leaves_an_upper_not_a_guess(self):
        net = np.zeros((1, 6, 6, 3, 2), dtype=object)
        net[0, 4, 1, 0, 1] = 160
        low = np.array([0], object)
        upper = np.array([160**2 * 256], object)
        loose = certify(net, low, upper, 10**12, budget=0)
        tight = certify(net, low, upper, 10**12)
        self.assertEqual(loose["nominal_ceil_pm"], 40)
        self.assertEqual(tight["nominal_floor_pm"], 20)
        self.assertEqual(tight["nominal_ceil_pm"], 20)
        self.assertIsNone(loose["witness"])
        self.assertEqual(tight["rounded_mesh_ceil_pm"], 22)


class RetainedTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model = setup()

    def test_retained_peaks_above_the_largest_nodal_value(self):
        for i, pm in ((1, 434712), (2, 1297846)):
            with self.subTest(generation=i):
                path = HERE / f"fine-full-{i}.json"
                report = assess(path, self.model)
                self.assertEqual(report, read(path.with_suffix(".bounds.json")))
                peak = report["peak"]
                self.assertEqual(peak["nominal_floor_pm"], pm)
                self.assertEqual(peak["nominal_ceil_pm"], pm + 1)
                self.assertGreater(pm, report["measured_pm_floor"] + 1)
                self.assertLess(
                    peak["rounded_mesh_ceil_pm"], report["first_split_pm_ceil"]
                )
                self.assertIsNone(report["supplemental_1pct"])
                self.assertIsNone(report["benchmark_verdict"])
                a, b = peak["witness"]["points_m"]
                self.assertEqual(a[::2], b[::2])
                self.assertNotEqual(a[1], b[1])

    def test_witness_must_recover_the_claimed_value(self):
        path = HERE / "fine-full-2.json"
        field = load_field(path, read(path))[:, [0, 2]]
        peak = read(path.with_suffix(".bounds.json"))["peak"]
        _, layers, cells, links, _, _, _, xyz = self.model
        changed = copy.deepcopy(peak)
        changed["nominal_floor_pm"] += 1
        with self.assertRaisesRegex(ValueError, "witness value"):
            check_witness(changed, field, layers, cells, links, xyz)
        changed["witness"]["parameters"][0] = -1
        with self.assertRaisesRegex(ValueError, "invalid depth"):
            check_witness(changed, field, layers, cells, links, xyz)

    def test_extra_subdivision_unnecessary_when_a_node_attains_the_maximum(self):
        path = HERE / "fine-full-3.json"
        data = assess(path, self.model)
        self.assertEqual(data, read(path.with_suffix(".bounds.json")))
        self.assertTrue(data["nominal_attained"])
        self.assertEqual(data["peak"]["bisections"], 0)
        self.assertIsNone(data["peak"]["witness"])
        self.assertEqual(data["peak"]["nominal_floor_pm"], data["measured_pm_floor"])
        self.assertEqual(data["peak"]["rounded_mesh_ceil_pm"], 6624096)
        self.assertIsNone(data["supplemental_1pct"])

    def test_selective_depth_refinement_preserves_the_original_certificate(self):
        path = HERE / "fine-full-7.json"
        result = selective_report(path, self.model)
        self.assertEqual(result, read(path.with_suffix(".selective.json")))
        original = read(path.with_suffix(".bounds.json"))["peak"]
        self.assertEqual(original["bisections"], 4096)
        self.assertLess(result["peak"]["bisections"], original["bisections"])
        self.assertEqual(
            result["peak"]["witness"]["points_m"], original["witness"]["points_m"]
        )
        self.assertEqual(
            result["intersection"],
            {
                "nominal_floor_pm": 18507713,
                "nominal_ceil_pm": 18507714,
                "rounded_mesh_ceil_pm": 18507716,
            },
        )
        self.assertIsNone(result["benchmark_verdict"])
