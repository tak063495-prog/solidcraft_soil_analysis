"""Portable checks for the Windows trial's data selection and result comparison."""

import base64
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from scripts import trial_pack as pack


class Trial(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        self.dest = root / "export"
        self.job = root / "Column"
        (self.job / "ground").mkdir(parents=True)
        self.spec = pack.SAMPLES["Column"]
        for source, example in zip(pack.INPUTS, self.spec[3], strict=True):
            (self.job / source).write_bytes(
                (pack.EXAMPLES / (example + ".json")).read_bytes()
            )
        result = b'{"complete":true}'
        (self.job / "stage-results.json").write_bytes(result)
        self.model = {
            "solver": "known",
            "result": pack.sha(result),
            "pages": [{"label": "応力経路"}],
            "frames": [{"name": "example"}],
            "attempts": {"accepted": 2, "rejected": 1},
            "csv": {"stage-summary.csv": "a,b\n1,2\n"},
        }
        (self.job / "report.html").write_bytes(pack.stage_report.render(self.model))

    def collect(self, solver="known"):
        with patch.object(pack.stage_report, "collect", return_value=self.model):
            return pack.collect(self.job, self.spec, solver, self.dest)

    def test_time_only(self):
        data = b'{\n  "elapsed_seconds": 2e-7,\n  "residual": 1.1,\n  "elapsed_seconds": 0.42\n}'
        replacement = data.replace(b"2e-7", b"1.2e+3").replace(b"0.42", b"6")
        self.assertEqual(pack.fingerprint(data), pack.fingerprint(replacement))
        self.assertNotEqual(
            pack.fingerprint(data), pack.fingerprint(data.replace(b"1.1", b"1.2"))
        )
        self.assertNotEqual(
            pack.fingerprint(data), pack.fingerprint(data.replace(b"0.42", b"null"))
        )

    def test_report_retains_the_verified_data(self):
        sample = self.collect()
        for name, data in sample["downloads"].items():
            self.assertEqual(
                base64.b64decode(data, validate=True), (self.dest / name).read_bytes()
            )
        reader = (self.dest / "report.html").read_bytes()
        self.assertIn(b"URLSearchParams", reader)
        self.assertIn(
            (self.job / "report.html").read_bytes().split(b"</body></html>")[0], reader
        )

    def test_swapped_case(self):
        (self.job / "stages.json").write_bytes(
            (pack.EXAMPLES / "stages-joint-water-cycle.json").read_bytes()
        )
        with self.assertRaisesRegex(ValueError, "unexpected input"):
            self.collect()

    def test_solver_and_report_must_match(self):
        with self.assertRaisesRegex(ValueError, "mismatch"):
            self.collect("another")
        (self.job / "report.html").write_text("changed", encoding="utf8")
        with self.assertRaisesRegex(ValueError, "mismatch"):
            self.collect()

    def test_result_must_match(self):
        (self.job / "stage-results.json").write_bytes(b'{"complete":false}')
        with self.assertRaisesRegex(ValueError, "incomplete or changed"):
            self.collect()

    def test_no_existing_output(self):
        for name in ("trial", "trial.zip"):
            with self.subTest(name=name):
                root = self.job / name.split(".")[0]
                item = self.job / name
                item.write_bytes(b"existing")
                with self.assertRaisesRegex(ValueError, "new output"):
                    pack.pack(self.job, self.job, root, None)
                self.assertEqual(item.read_bytes(), b"existing")
                item.unlink()
