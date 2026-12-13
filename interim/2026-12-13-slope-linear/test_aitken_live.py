import copy
import json
import tempfile
import unittest
from pathlib import Path

from aitken_job import enabled
from aitken_live import LIVE, verify
from compare import events, load
from experiment import REFERENCE


class IntegratedAitkenTests(unittest.TestCase):
    def test_all_newton_and_linear_events_and_final_state_reproduced(self):
        actual = verify(LIVE)
        self.assertEqual(actual, load(LIVE / "summary.json"))
        self.assertEqual(actual["trial"]["newton"], 22)
        self.assertTrue(actual["trial"]["accepted"])

    def test_reject_forged_linear_residual_or_different_option(self):
        trace = events(LIVE / "h7.jsonl")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path / "build.json").write_bytes((LIVE / "build.json").read_bytes())
            for index, area, field, value in [
                (0, "settings", "geostatic_aitken", False),
                (3, "linear_solve", "true_relative_residual", 1e-12),
            ]:
                with self.subTest(field=field):
                    modified = copy.deepcopy(trace)
                    modified[index][area][field] = value
                    (path / "h7.jsonl").write_bytes(
                        b"".join(json.dumps(row).encode() + b"\n" for row in modified)
                    )
                    with self.assertRaises(ValueError):
                        verify(path)

    def test_fresh_job_only_enables_relaxation(self):
        old = {"stages": [{"name": "demo"}], "settings": load(REFERENCE)["settings"]}
        result = enabled(old)
        self.assertIs(result["settings"].pop("geostatic_aitken"), True)
        self.assertEqual(result, old)
        self.assertNotIn("geostatic_aitken", old["settings"])
        for key, value in (
            ("tangent_perturbation", 1e-9),
            ("maximum_newton_iterations", 36),
            ("relative_force_tolerance", 1e-6),
        ):
            with self.subTest(key=key), self.assertRaises(ValueError):
                enabled(old | {"settings": old["settings"] | {key: value}})
