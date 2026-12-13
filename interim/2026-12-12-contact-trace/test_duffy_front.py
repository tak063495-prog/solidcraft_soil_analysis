import tempfile
import unittest
from pathlib import Path

import numpy as np
from duffy_front import DETAIL, details, inputs, kernel
from front_policy import (
    HERE,
    RULES,
    TOL,
    breakdown,
    counts_and_bounds,
    digest,
    focus,
    load,
    minimum_count,
    neighbours,
    policies,
    regions,
    states,
)


class FrontTests(unittest.TestCase):
    def test_child_layout(self):
        p = regions(5).reshape(2, 1024, 3, 2)
        c = regions(6).reshape(2, 4, 1024, 3, 2)
        np.testing.assert_array_equal(c[:, 0, :, 0], p[:, :, 0])
        np.testing.assert_array_equal(c[:, 1, :, 1], p[:, :, 1])
        np.testing.assert_array_equal(c[:, 2, :, 2], p[:, :, 2])
        np.testing.assert_array_equal(c[:, 3, :, 0], (p[:, :, 0] + p[:, :, 1]) / 2)

    def test_states_include_closed_without_slide(self):
        counts = np.array(
            [[[36, 0], [0, 0], [12, 0], [0, 36], [20, 16], [0, 12], [11, 11]]],
            dtype="u1",
        )
        np.testing.assert_array_equal(states(counts, 36), [np.arange(1, 8)])
        counts[0, 6] = [144, 144]
        with self.assertRaises(ValueError):
            states(counts, 144)

    def test_star_stops_at_vertex_and_crosses_diagonal(self):
        tri = regions(2)
        tags = np.full((len(tri), 1), 2, dtype="u1")
        tags[0, 0] = 4
        row = neighbours(tri, tags)[:, 0]
        self.assertEqual(row[16], 6)
        self.assertEqual(row[1], 2)
        expected = {tuple(point) for point in tri[0]}
        np.testing.assert_array_equal(
            row == 6, [any(tuple(p) in expected for p in t) for t in tri]
        )

    def test_opening_resets_carry_only_if_neighbours_open(self):
        coarse = np.array([[2, 2, 2, 1, 1, 2], [2, 4, 2, 2, 1, 2]], dtype="u1")
        masks = policies(regions(0), coarse)
        self.assertFalse(masks["mixed"].any())
        self.assertTrue(masks["static"].all())
        np.testing.assert_array_equal(masks["adjacent"][1], [0, 1, 0, 1, 0, 0])
        np.testing.assert_array_equal(masks["carry"][0], [0, 1, 1, 1, 0, 0])
        for k in RULES[:3]:
            np.testing.assert_array_equal(
                masks[k][:, :3], policies(regions(0), coarse[:, :3])[k]
            )

    def test_both_faces_and_small_tail(self):
        z = np.array([[1e9, TOL], [1e-11, 0], [2e-11, 0]])
        scale = np.array([1.0, 2.0])
        count, bound = counts_and_bounds(
            z, scale, np.array([[1, 0], [0, 0], [0, 0]], bool)
        )
        np.testing.assert_array_equal(count, [1, 0])
        np.testing.assert_allclose(
            bound, np.sqrt(2) * np.array([3e-11, TOL / 2]), atol=0, rtol=2e-16
        )
        np.testing.assert_array_equal(minimum_count(z, scale), [1, 0])

    def test_projection_keeps_opposing_forces(self):
        data = np.zeros((2, 1), dtype=DETAIL)
        data["norm"][:, 0] = [2, 1]
        data["dot"][:, 0] = [2, -1]
        result = focus(
            data, 0, {"k": np.array([[False], [True]])}, np.array([1.0]), 1.0
        )
        self.assertEqual(result["rules"]["k"]["share"], -1)
        self.assertEqual(result["rules"]["k"]["omitted"], 2 * np.sqrt(2))

    def test_partition(self):
        coarse = np.array([1, 2, 4, 6, 7])[:, None]
        fine = np.array([4, 6, 4, 6, 3])[:, None]
        result = breakdown(coarse, fine, np.ones((5, 1)), np.ones(1), 0)
        for item in result.values():
            self.assertEqual(item["occurrences"], 1)

    def test_short_files_are_not_valid(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path / "front.bin").write_bytes(bytes(DETAIL.itemsize))
            with self.assertRaisesRegex(ValueError, "partial"):
                details(path)
            (path / "jump-5.bin").write_bytes(b"")
            with self.assertRaisesRegex(ValueError, "changed history"):
                inputs(path, "plus")

    def test_archive(self):
        import hashlib

        folder = HERE / "duffy-front"
        for side in ("plus", "minus"):
            report = load(folder / f"policy-{side}.json")
            audit = folder / f"audit-{side}.json"
            self.assertEqual(
                load(audit)["inputs"], digest(HERE / f"duffy-pair-{side}.json")
            )
            self.assertEqual(
                load(audit)["source"], hashlib.sha256(kernel()[1]).hexdigest()
            )
            self.assertEqual(report["audit"], digest(audit))
            self.assertEqual(report["side"], side)
            self.assertIsNone(report["full_history_relative_upper"])
            self.assertEqual(report["at_fine_peak"]["step"], 3427)
            self.assertEqual(report["groups"]["anchors"]["steps"], 448)
            summary = report["groups"]["all"]
            self.assertEqual(summary["steps"], 4156)
            self.assertEqual(
                [summary["rules"][k]["at_or_above"] for k in RULES], [530, 338, 0, 0]
            )
            self.assertGreater(report["peak_residuals"][1]["value"], TOL)
            self.assertLess(report["peak_residuals"][0]["value"], TOL)
