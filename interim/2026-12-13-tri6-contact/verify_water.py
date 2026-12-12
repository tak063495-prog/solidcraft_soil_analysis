"""Recompute exact hydraulic checks on the saved samples. No solver needed."""

from copy import deepcopy
import hashlib
import json
import unittest

import numpy as np

from series import HERE, load
from verify import report
from water import GROUPS, PRESSURES, contact, darcy, loads, setting


class WaterStudy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = load(HERE / "water.json")
        cls.cases = cls.data["cases"]
        cls.fields = cls.data["affine"]
        mesh = setting("affine", "legacy-4")[0]
        cls.nodes = np.array(load(mesh)["nodes"])

    def test_exact_darcy_field(self):
        self.assertEqual(darcy(self.nodes, self.fields["darcy"]), self.fields["errors"])
        for key, index in (
            ("head_m", 0),
            ("pore_kpa", 5),
            ("points", 6),
            ("points", 10),
        ):
            with self.subTest(key=key, index=index):
                bad = deepcopy(self.fields["darcy"])
                if key == "points":
                    bad[key][0][index] += 1e-5
                else:
                    bad[key][index] += 1e-5
                with self.assertRaises(ValueError):
                    darcy(self.nodes, bad)

    def test_pressure_trace_and_consistent_nodal_load(self):
        boundary = self.fields["boundary"]
        exact = loads(self.nodes, boundary)
        for name, values in self.fields["samples"].items():
            for group in ("affine", "combined"):
                case = self.cases[group + "-" + name]
                metrics = contact(values, case["points"])
                for frame in case["stages"][1:-1]:
                    self.assertEqual(frame, {**metrics, **exact})
            bad = deepcopy(values)
            bad[0][4], bad[1][4] = bad[1][4], bad[0][4]
            with self.assertRaisesRegex(ValueError, "contact pressure"):
                contact(bad, len(values))
        bad = deepcopy(boundary)
        # Balance the change so that an audit of the resultant alone would pass.
        bad["faces_kn"][0][0][2] += 0.01
        bad["faces_kn"][0][1][2] -= 0.01
        with self.assertRaisesRegex(ValueError, "consistent face load"):
            loads(self.nodes, bad)
        bad = deepcopy(boundary)
        bad["nodal_kn"][2] += 0.01
        with self.assertRaisesRegex(ValueError, "nodal pressure load"):
            loads(self.nodes, bad)

    def test_water_invariance_and_package_coverage(self):
        self.assertEqual(
            set(self.cases), {g + "-" + n for g, ns in GROUPS.items() for n in ns}
        )
        self.assertEqual(len(self.cases), 22)
        self.assertEqual(sum(row["frames"] for row in self.cases.values()), 126)
        total = 0
        for group, names in GROUPS.items():
            for name in names:
                row = self.cases[group + "-" + name]
                case = setting(group, name)[2]
                encoded = (json.dumps(case, indent=2) + "\n").encode()
                self.assertEqual(
                    hashlib.sha256(encoded).hexdigest(), row["case_sha256"]
                )
                self.assertLess(row["max_force"], 1e-8)
                self.assertEqual(row["frames"], len(case["stages"]) + 1)
                kind, order = name.split("-")
                self.assertEqual(
                    row["points"], int(order) ** 2 * (6 if kind == "symmetric" else 2)
                )
                if group not in PRESSURES:
                    self.assertNotIn("stages", row)
                    self.assertEqual(row["audit"], "soil-fem-stage-verification/2")
                    continue
                total += row["frames"] * row["points"]
                self.assertEqual(
                    row["audit"], "soil-fem-wet-joint-independent-verification/1"
                )
                self.assertLess(row["maximum_physical_load_component_error_kn"], 1e-9)
                self.assertLess(row["maximum_exported_pressure_difference_kpa"], 1e-8)
                for key in ("loads_sha256", "flow_sha256"):
                    self.assertEqual(row[key], self.cases[group + "-" + names[0]][key])
                self.assertEqual(row["flow_sha256"] is None, group in ("column", "mcc"))
                for expected, frame in zip(
                    PRESSURES[group], row["stages"], strict=True
                ):
                    goal = 20.3 if expected is None else expected
                    self.assertAlmostEqual(frame["mean_kpa"], goal, places=8)
                    np.testing.assert_allclose(
                        frame["resultant_a_kn"], [0, 0, -goal], rtol=0, atol=1e-9
                    )
                    self.assertLess(frame["pressure_kpa"], 1e-8)
                    self.assertLess(frame["face_kn"], 1e-9)
                    self.assertLess(frame["nodal_kn"], 1e-9)
        self.assertEqual(total, 19584)

    def test_reports_include_water_during_opening(self):
        for group in ("affine", "combined"):
            data = report(group)
            self.assertEqual(data["solver_binary_sha256"], self.data["solver_sha256"])
            for name, run in zip(GROUPS[group], data["runs"], strict=True):
                row = self.cases[group + "-" + name]
                self.assertEqual(run["sha256"], row["sha256"])
                self.assertTrue(
                    run["wet"] and run["same_schedule"] and run["same_water_forces"]
                )
                self.assertEqual(
                    (run["accepted"], run["rejected"]),
                    (36, 3) if group == "combined" else (16, 0),
                )
                for field, frame in zip(row["stages"], run["frames"], strict=True):
                    self.assertEqual(frame["max_water_force_difference_kn"], 0.0)
                    metric = frame["metrics"][0]
                    self.assertAlmostEqual(field["mean_kpa"], metric["mean_water_kpa"])
                    self.assertAlmostEqual(
                        metric["mean_total_kpa"],
                        field["mean_kpa"] + metric["mean_pressure_kpa"],
                    )
                    np.testing.assert_allclose(
                        metric["water_force_a_kn"],
                        field["resultant_a_kn"],
                        rtol=0,
                        atol=1e-12,
                    )
                    if frame["name"] in ("open", "reload"):
                        self.assertAlmostEqual(metric["open_m2"], 1)
                        self.assertEqual(metric["mean_pressure_kpa"], 0.0)
                        self.assertAlmostEqual(metric["mean_total_kpa"], 20.3)
                if group == "combined":
                    final = run["frames"][-1]["metrics"][0]
                    if run["points"] in (32, 96):
                        self.assertEqual(final["slip_m2"], 0)
                    else:
                        self.assertGreater(final["slip_m2"], 0.01)


if __name__ == "__main__":
    unittest.main()
