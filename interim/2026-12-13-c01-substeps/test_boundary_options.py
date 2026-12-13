import copy
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from assess import GRID, STAGES
from boundary_audit import changed_fields, check_control, compare_stage
from boundary_options import options
from boundary_prepare import DELTA, PATCH, prepare
from roots_audit import audit_trace
from transfer import transfer_case
from uniform import HERE, LEVELS, path_case, read, sha


class BoundaryOptionsTests(unittest.TestCase):
    def test_only_declared_settings_change(self):
        for n in LEVELS:
            for reduced in (False, True):
                case = options(n, reduced=reduced)
                settings = case["settings"]
                self.assertIs(settings.pop("mc_seed_void_ratio"), True)
                self.assertIs(
                    case["joint_system"]["global_step_control"]["path_error"].pop(
                        "one_sided_reclosure"
                    ),
                    True,
                )
                named = settings.pop("boundary_refinements")
                self.assertEqual(
                    named.pop("reload"), {"minimum_contact_substeps": n // 16}
                )
                if reduced:
                    self.assertEqual(
                        named.pop("open"), {"minimum_increment": 1 / (262144 * n)}
                    )
                self.assertEqual(named, {})
                self.assertEqual(
                    case,
                    transfer_case(n)
                    if reduced
                    else path_case("original", n, refine_local=True),
                )

    def test_unchanged_caps_and_private_source(self):
        self.assertEqual(sha(PATCH), DELTA)
        with self.assertRaisesRegex(ValueError, "subdirectory"):
            prepare(HERE)
        patch = PATCH.read_text(encoding="utf8")
        added = [line for line in patch.splitlines() if line.startswith("+")]
        self.assertFalse(
            any(
                '"reload"' in line or '"open"' in line or "1787" in line
                for line in added
            )
        )

    def test_stage_change_is_not_lost_at_endpoints(self):
        a = np.zeros((GRID * len(STAGES), 4))
        b = a.copy()
        b[GRID - 1, 1] = 1
        b[GRID, 1] = 1
        self.assertEqual(changed_fields(a, b), list(STAGES[:2]))
        self.assertEqual(
            compare_stage([b"a", b"b"], [b"a"])["first_different_trial"], 2
        )
        self.assertEqual(compare_stage([b"a"], [b"c"])["first_different_trial"], 1)
        self.assertIsNone(compare_stage([b"a"], [b"a"])["first_different_trial"])

    def test_control_identity_includes_rejections_and_all_fields(self):
        prior = read(HERE / "reload.json")["levels"]["256"]
        self.assertEqual(check_control(prior, prior)["identical_field_files"], 22)
        actual = read(HERE / "boundary-control.json")
        for key in (
            "trace_sha256",
            "dissipation_sha256",
            "reference_sha256",
            "attempts",
            "accepted",
            "identical_field_files",
            "coordinates",
        ):
            self.assertEqual(actual[key], check_control(prior, prior)[key])
        self.assertNotEqual(actual["input_sha256"], prior["input_sha256"])
        self.assertEqual((actual["attempts"], actual["accepted"]), (3588, 3132))
        for key in (
            "trace_sha256",
            "fields",
            "stages",
            "closing_audit",
            "dissipation_sha256",
            "reassembly",
        ):
            entry = copy.deepcopy(prior)
            entry[key] = None
            with self.assertRaisesRegex(ValueError, "non-equivalent"):
                check_control(prior, entry)

    def test_crossing_guard_uses_the_current_stage(self):
        case = options(256, reduced=True)
        edge = case["settings"]["minimum_increment"]
        row = {
            "stage": "recontact",
            "accepted": True,
            "rolled_back": False,
            "from": 0,
            "to": 2 * edge,
            "path": {
                "masks": [1, 0, 0],
                "closing": [[0, [2.25, -0.25, -1.25]]],
                "event": None,
                "rejected": False,
                "next": edge,
            },
        }
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            (work / "input.json").write_text(json.dumps(case), encoding="utf8")
            trace = work / "trace.jsonl"
            trace.write_text(json.dumps(row) + "\n", encoding="utf8")
            self.assertEqual(
                audit_trace(work, sha(trace))["boundary_minima"], {"open": edge / 4}
            )
            row["stage"] = "open"
            trace.write_text(json.dumps(row) + "\n", encoding="utf8")
            with self.assertRaisesRegex(ValueError, "unresolved internal closure"):
                audit_trace(work, sha(trace))
