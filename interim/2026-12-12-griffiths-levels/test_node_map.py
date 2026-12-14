import copy
import json
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np
from node_map import HERE, collect, render


class NodeViewer(unittest.TestCase):
    def test_held_4800_passes_each_depth_but_not_depth_variation(self):
        branch = HERE.parent / "2026-12-13-slope-linear"
        folder = branch / "full-gravity"
        receipt = json.loads((branch / "hold-replay" / "4096.json").read_bytes())
        meta = json.loads((folder / "level.json").read_bytes())
        self.assertEqual(meta["files_sha256"]["result.json"], receipt["result"])
        self.assertEqual(
            meta["solver_binary_sha256"],
            receipt["recomputed"]["identity"]["solver_binary_sha256"],
        )
        self.assertEqual(
            meta["final_relative_physical_force_residual"],
            receipt["recomputed"]["physical"],
        )
        self.assertEqual([meta["accepted"], meta["rejected"]], [122, 7])
        self.assertTrue(meta["independent_audit_passed"])
        self.assertFalse(meta["original_level"])
        self.assertFalse(meta["complete_series_evaluated"])
        self.assertEqual(meta["continuum_verdict"], "indeterminate")
        info = collect([folder, HERE / "xy1-ny1", HERE / "diagnostic-xy1-secant"])
        self.assertEqual(render(info), (branch / "held-nodes.html").read_bytes())
        sample = info["cases"][0]
        self.assertEqual(sample["verdict"], "pass")
        self.assertLess(max(sample["depthScores"]), 0.05)
        self.assertLess(sample["peakError"], 0.10)
        self.assertGreater(sample["spread"]["ratio"], 0.01)
        self.assertEqual(sample["spread"]["pair"], [0, 2])
        self.assertEqual(sample["spread"]["node"] + 1, 102)
        self.assertAlmostEqual(sample["spread"]["mm"], 0.2181888280238885)
        self.assertEqual(info["xy"][101], [31, 0.5])

    @classmethod
    def setUpClass(cls):
        cls.record = collect([HERE / "xy1-ny1"])

    def test_every_sample_and_depth(self):
        info = self.record
        case = info["cases"][0]
        self.assertEqual(render(info), (HERE / "xy1-map.html").read_bytes())
        self.assertEqual(len(info["xy"]), 661)
        self.assertEqual(case["rank"][0], 99)
        self.assertEqual(info["xy"][99], [30, 1])
        u = np.array(case["fields"])
        ref = np.array(info["reference"])
        self.assertEqual(u.shape, (3, 661, 2))
        norms = np.linalg.norm(u - ref, axis=(1, 2)) / np.linalg.norm(ref)
        np.testing.assert_allclose(norms, case["depthScores"], rtol=1e-14)
        self.assertGreater(max(norms), 0.15)
        self.assertEqual(case["verdict"], "fail")
        np.testing.assert_allclose(
            np.argsort(-np.sum((u - ref) ** 2, axis=(0, 2)))[:10], case["rank"]
        )
        self.assertAlmostEqual(
            sum(v * v for v in case["modes"][:3]), case["modes"][3] ** 2
        )

    def test_no_script_injection_and_no_accidental_reuse(self):
        bad = copy.deepcopy(self.record)
        bad["cases"][0]["label"] = "</script><script>unexpected"
        self.assertNotIn(b"</script><script>unexpected", render(bad))
        with self.assertRaisesRegex(ValueError, "duplicate"):
            collect([HERE / "xy1-ny1"] * 2)
        with self.assertRaises(ValueError):
            collect([])

    def test_changed_summary_is_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d) / "copy"
            shutil.copytree(HERE / "xy1-ny1", folder)
            path = folder / "level.json"
            data = json.loads(path.read_bytes())
            data["five_percent_verdict"] = "pass"
            path.write_text(json.dumps(data), encoding="utf8")
            with self.assertRaisesRegex(ValueError, "changed"):
                collect([folder])
