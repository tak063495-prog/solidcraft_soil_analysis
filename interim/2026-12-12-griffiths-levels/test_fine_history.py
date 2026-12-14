"""Exercise the verified offline material and nodal fields without access to runs/."""

import copy
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from fine_half import geometry
from fine_history import (
    PAGE,
    aggregate,
    embedded,
    extend,
    pack,
    render,
    totals,
    unpack,
    validate_page,
)


class PrismTests(unittest.TestCase):
    def test_quadrature_uses_volume_not_point_frequency(self):
        weights = np.ones((6, 27))
        weights[0, 0] = 80
        eq = np.zeros_like(weights)
        eq[0, 0] = 0.004
        eq[3:] = 0.001
        a = aggregate(eq, 2 * eq, weights)
        np.testing.assert_allclose(
            a, [[0.002, 0.004, 0.5, 0.004, 1], [0.001, 0.001, 1, 0.002, 81]]
        )
        stats = totals(a, np.array([160.0, 81.0]))
        self.assertEqual(stats["positive"], 82)
        self.assertAlmostEqual(stats["volume_fraction"], 161 / 241)
        self.assertAlmostEqual(stats["work_kn_m"], 0.802)
        weights[-1, -1] = 0
        with self.assertRaisesRegex(ValueError, "invalid material"):
            aggregate(eq, eq, weights)
        a[0, 4] = 0
        with self.assertRaisesRegex(ValueError, "prism statistics"):
            totals(a, np.ones(2))

    def test_bad_dimensions_and_nonfinite_data(self):
        with self.assertRaises(ValueError):
            unpack({"materials": pack(np.zeros((320, 5)))}, "materials")
        bad = np.zeros((1600, 5))
        bad[0, 0] = np.inf
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            unpack({"materials": pack(bad)}, "materials")


class FineHistoryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = embedded(PAGE)
        cls.full = geometry()[1]

    def test_extend_preserves_existing_snapshots(self):
        d = self.data
        prefix = {**d, "through": 2, "terminal": False, "frames": d["frames"][:2]}
        longer = {**prefix, "through": 3, "frames": d["frames"][:3]}
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "section.html"
            path.write_bytes(render(prefix))
            for altered in (prefix, {**longer, "job_id": "different"}):
                with self.assertRaisesRegex(ValueError, "history prefix"):
                    extend(path, altered)
                self.assertEqual(path.read_bytes(), render(prefix))
            broken = copy.deepcopy(longer)
            broken["frames"][2]["materials"]["sha256"] = "0" * 64
            with self.assertRaisesRegex(ValueError, "digest"):
                extend(path, broken)
            self.assertEqual(list(path.parent.iterdir()), [path])
            self.assertEqual(path.read_bytes(), render(prefix))
            extend(path, longer)
            self.assertEqual(path.read_bytes(), render(longer))

    def test_weights_reference_and_yielded_region(self):
        d = self.data
        self.assertAlmostEqual(sum(d["volume_m3"]), 110.0)
        self.assertEqual(sorted(n for n in d["reference"] if n), list(range(1, 662)))
        a, b = d["frames"][:2]
        self.assertEqual([a["progress"], b["progress"]], [0.25, 0.5])
        self.assertFalse(unpack(a, "materials").any())
        self.assertEqual(b["stats"]["positive"], 38622)
        self.assertAlmostEqual(b["stats"]["volume_fraction"], 0.37023803319962106)
        self.assertAlmostEqual(b["stats"]["work_kn_m"], 0.0713848222724389)
        c = d["frames"][2]
        self.assertEqual(c["progress"], 0.6796875)
        self.assertEqual(c["stats"]["positive"], 55125)
        self.assertAlmostEqual(c["stats"]["volume_fraction"], 0.5030033178552237)
        loc = d["reference"].index(102)
        self.assertEqual(d["xz"][loc], [31, 0.5])
        node = unpack(b, "displacement_m")[:, loc]
        self.assertAlmostEqual(
            np.linalg.norm(node[2] - node[0]) * 1000, 0.0001336623073666
        )

    def test_changed_case_fields_or_time_rejected(self):
        for key, val, reason in (
            ("source", 2, "checkpoint"),
            ("progress", 0.75, "checkpoint"),
            ("audit_sha256", "0" * 64, "source"),
            ("force", 1.0, "checkpoint"),
        ):
            d = copy.deepcopy(self.data)
            d["frames"][0][key] = val
            with self.assertRaisesRegex(ValueError, reason):
                validate_page(d, self.full)
        d = copy.deepcopy(self.data)
        item = d["frames"][1]
        item["materials"]["sha256"] = "f" * 64
        with self.assertRaisesRegex(ValueError, "digest"):
            validate_page(d, self.full)
        item["materials"] = d["frames"][0]["materials"]
        with self.assertRaisesRegex(ValueError, "totals"):
            validate_page(d, self.full)
        d = copy.deepcopy(self.data)
        d["frames"][0]["displacement_m"] = d["frames"][1]["displacement_m"]
        with self.assertRaisesRegex(ValueError, "displacement audit"):
            validate_page(d, self.full)
        d = copy.deepcopy(self.data)
        d["reference"][0] = 9999
        with self.assertRaisesRegex(ValueError, "different grid"):
            validate_page(d, self.full)
