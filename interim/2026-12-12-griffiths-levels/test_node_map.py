import copy
import json
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np
from node_map import HERE, collect, render


class NodeViewer(unittest.TestCase):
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
