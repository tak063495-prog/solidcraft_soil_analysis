"""Keep the offline full-width comparison bound to the checked load sequence."""

import copy
import tempfile
import unittest
from pathlib import Path

from audit_level import HERE
from full_view import PAGE, build, extend, render, verify_record
from secant_path import read


class HistoryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.n = sum(
            p.stem.removeprefix("fine-full-").isdigit()
            for p in HERE.glob("fine-full-*.json")
        )
        cls.data = build(cls.n, (HERE / "fine-full-end.json").is_file())
        cls.d = read(HERE / "fine-full-1.json")

    def test_offline_view_is_reproducible(self):
        self.assertEqual(PAGE.read_bytes(), render(self.data))
        first = self.data["frames"][0]
        self.assertTrue(first["same_steps"])
        self.assertIsNotNone(first["half"])
        self.assertIsNone(first["metrics"])
        self.assertEqual(first["gravity"], 0.25)
        self.assertEqual(len(self.data["xz"]), 3321)
        self.assertEqual(sum(v > 0 for v in self.data["reference"]), 661)
        third = self.data["frames"][2]
        self.assertEqual((third["accepted"], third["rejected"]), (24, 2))
        self.assertEqual(third["gravity"], 87 / 128)
        self.assertAlmostEqual(third["plastic"], 0.503003317855)
        self.assertTrue(third["same_steps"])
        self.assertIsNone(third["metrics"])
        self.assertIsNone(third["peak"]["witness"])
        self.assertEqual(third["peak"]["rounded_mesh_ceil_pm"], 6624096)

    def test_wrong_job_incomplete_force_or_early_score_rejected(self):
        for change in ("source", "force", "score", "reflection"):
            with self.subTest(change=change):
                d = copy.deepcopy(self.d)
                if change == "source":
                    d["full"]["source"]["job_id"] = "other"
                elif change == "force":
                    d["full"]["measured"]["relative_force"] = 1.1e-8
                elif change == "score":
                    d["full_displacement_metrics"] = {"five_percent_verdict": "pass"}
                else:
                    d["independent_full_width_solve"] = False
                with self.assertRaises(ValueError):
                    verify_record(d, 1)

    def test_append_rejects_stale_or_changed_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "history.html"
            first = {**self.data, "frames": self.data["frames"][:1]}
            path.write_bytes(render(first))
            with self.assertRaisesRegex(ValueError, "prefix"):
                extend(path, first)
            full = {**self.data, "frames": [*first["frames"], {"source": 2}]}
            extend(path, full)
            self.assertEqual(render(full), path.read_bytes())
            original = path.read_bytes() + b" "
            path.write_bytes(original)
            with self.assertRaisesRegex(ValueError, "prefix"):
                extend(path, {**full, "frames": [*full["frames"], {"source": 3}]})
            self.assertEqual(original, path.read_bytes())
