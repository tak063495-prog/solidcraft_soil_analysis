"""Independent checks of the all-node C-01 opening margin decomposition."""

import json
import unittest

import numpy as np
from opening_force import (
    GRID,
    HERE,
    SPLIT,
    counts,
    masks,
    operators,
    read,
    sha,
    split_sources,
    weights,
)


class OpeningForceTests(unittest.TestCase):
    def test_view_preserves_only_the_verified_comparison(self):
        from opening_force_view import render

        report = read(HERE / "opening-force.json")
        self.assertEqual(render(report), (HERE / "opening-force.html").read_bytes())
        report["points"][0]["observed"][2] += 0.1
        with self.assertRaisesRegex(ValueError, "point contributions"):
            render(report)
        report["study_sha256"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "source"):
            render(report)

    def test_spring_in_series_and_release(self):
        # Elastic free end k=3, sliding joint k=2, prescribed end at rest.
        c = np.array([[[-1.0, 1.0], [0.0, 0.0], [0.0, 0.0]]])
        for active in (True, False):
            matrix, lift = operators(
                np.diag([1.0, 3.0]),
                c,
                [4.0],
                [2.0],
                np.ones(1),
                np.array([active]),
                np.array([1]),
            )
            np.testing.assert_allclose(lift.ravel(), [-0.4 if active else 0.0, 1.0])
            np.testing.assert_allclose(
                matrix, [[1.2 if active else 0.0, 0.0], [0.0, 0.0]]
            )

    def test_history_has_same_margin(self):
        rng = np.random.default_rng(5)
        reactions = rng.normal(size=(2, 3, 13, 9))
        margins = np.diff(reactions, axis=1) ** 2
        expected = (margins[:, 0] - margins[:, 1]).sum(axis=(1, 2))
        w = weights(reactions)
        self.assertAlmostEqual(
            (w * (reactions[1] - reactions[0])).sum(), expected[1] - expected[0]
        )

    def test_increment_carries_to_later_samples(self):
        w = np.array([[[2.0], [4.0], [-3.0], [0.0]]])
        delta = np.array([[[1.0], [3.0], [3.0], [5.0]]])
        seen, made = split_sources(w, delta)
        np.testing.assert_array_equal(seen.ravel(), [2.0, 12.0, -9.0, 0.0])
        np.testing.assert_array_equal(made.ravel(), [3.0, 2.0, 0.0, 0.0])

    def test_reject_contact_disagreement_and_reclosure(self):
        s = np.ones((2, 3, 5, 2), dtype=int)
        s[:, :, 3:] = 0
        self.assertEqual(int(masks(s).sum()), 6)
        s[0, 0, 2, 1] = 0
        with self.assertRaisesRegex(ValueError, "histories"):
            masks(s)
        s[:, :, 1] = 0
        with self.assertRaisesRegex(ValueError, "histories"):
            masks(s)

    def test_counts_respect_exact_boundary(self):
        lines = [json.dumps([SPLIT - 1, 1, []])]
        lines += [
            json.dumps([SPLIT, i / (GRID * 2), []]) for i in range(1, GRID * 2 + 1)
        ]
        np.testing.assert_array_equal(counts(lines), np.full(GRID, 2))
        with self.assertRaisesRegex(ValueError, "skipped"):
            counts(lines[:2] + lines[3:])
        with self.assertRaisesRegex(ValueError, "incomplete"):
            counts(lines[:-1])

    def test_reconstruct_retained_attribution(self):
        r = read(HERE / "opening-force.json")
        self.assertEqual(sha(HERE / "matched.json"), r["study_sha256"])
        self.assertEqual(len(r["points"]), 32)
        rows = r["before_separation"]
        self.assertEqual([x["closed"] for x in rows], [32] * 10 + [24, 20, 11, 8])
        self.assertEqual(
            rows[4]["accepted"], {"original": [8, 8, 12], "matched": [7, 6, 12]}
        )
        self.assertGreater(r["margin"][0], 0)
        self.assertLess(r["margin"][1], 0)
        ref = np.array(r["by_level"]) - r["free_residual_by_level"]
        for key in ("observed", "generated"):
            by_point = np.array([p[key] for p in r["points"]])
            by_sample = np.array([x[key + "_by_level"] for x in rows])
            np.testing.assert_allclose(by_sample.sum(axis=0), ref, atol=1e-4, rtol=0)
            np.testing.assert_allclose(
                by_sample.sum(axis=1), by_point.sum(axis=0), atol=1e-10
            )
            self.assertEqual(
                np.argmin(by_point.sum(axis=0)) + 1, 7 if key == "observed" else 5
            )
