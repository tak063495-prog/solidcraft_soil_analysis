"""Only compare the same load, node ordering, and audited depth split."""

import unittest

import numpy as np
from depth_response import DEPTH_X, HERE, OUT, SECANT, paired, read, statistics
from node_map import collect, render


class DepthResponse(unittest.TestCase):
    def test_same_reference_nodes_and_expected_failure(self):
        data = collect([HERE / SECANT, HERE / DEPTH_X])
        self.assertEqual((HERE / "depth-x-map.html").read_bytes(), render(data))
        old, new = data["cases"]
        self.assertEqual(new["solver"], old["solver"])
        self.assertEqual(old["verdict"], "fail")
        self.assertEqual(new["verdict"], "fail")
        self.assertLess(max(new["depthScores"]), max(old["depthScores"]))
        self.assertGreater(new["spread"]["ratio"], old["spread"]["ratio"])
        self.assertLess(new["spread"]["ratio"], 0.01)
        self.assertGreater(new["peakError"], 0.10)
        final = read(OUT)["final"]
        fields = []
        for name, case, tag in zip(
            ("original", "x"), (old, new), (SECANT, DEPTH_X), strict=True
        ):
            field = np.asarray(case["fields"])
            fields.append(field)
            record = final[name]
            for key, value in statistics(field).items():
                self.assertAlmostEqual(value, record[key])
            self.assertEqual(record["gap_node"], 100)
            info = read(HERE / tag / "level.json")
            self.assertEqual(record["sha256"], info["files_sha256"]["result.json"])
            self.assertEqual(
                [record["accepted"], record["rejected"]],
                [info["accepted"], info["rejected"]],
            )
        changes = np.linalg.norm(fields[1] - fields[0], axis=-1)
        self.assertAlmostEqual(final["max_change_mm"], 1000 * changes.max())
        self.assertEqual(np.unravel_index(changes.argmax(), changes.shape), (2, 99))

    def test_mismatched_paths_are_visible(self):
        u = np.zeros((3, 661, 2))
        row = {
            "rows": [{"progress": 0.25}, {"progress": 0.5}],
            "rejections": [],
            "corrections": 2,
            "iterations": 3,
        }
        state = (0.5, row, u, "a")
        with self.assertRaisesRegex(ValueError, "different loads"):
            paired(state, (0.25, row, u, "b"))
        with self.assertRaisesRegex(ValueError, "site count"):
            paired(state, (0.5, row, u[:, :660], "b"))
        other = row | {"rows": [{"progress": 0.5}], "rejections": [[0, 1]]}
        result = paired(state, (0.5, other, u, "b"))
        self.assertFalse(result["same_acceptances"])
        self.assertFalse(result["same_rejected_steps"])

    def test_two_checkpoints_and_final_trace(self):
        data = read(OUT)
        self.assertEqual([r["progress"] for r in data.values()], [0.75, 0.9453125, 1.0])
        for row in data.values():
            self.assertTrue(row["same_acceptances"])
            self.assertTrue(row["same_rejected_steps"])
            self.assertEqual(row["original"]["accepted"], row["x"]["accepted"])
        self.assertLess(data["3"]["x"]["gap_mm"], data["3"]["original"]["gap_mm"])
        self.assertGreater(data["4"]["x"]["gap_mm"], data["4"]["original"]["gap_mm"])
