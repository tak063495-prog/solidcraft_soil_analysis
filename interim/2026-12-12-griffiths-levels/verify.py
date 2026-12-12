"""Check the archive decomposition, conditioning and preparation refusal paths."""

import json
from cutback import check_path
from audit_level import check_inputs, H9, diagnostic_metadata, select_level, sha
from pathlib import Path
import tempfile
import shutil
from retain import verify, check_verifier, check_diagnostic_tag
import unittest

import numpy as np
from audit_level import comparison, distinct_inputs, prepare, REFERENCE, ROOT, HERE
from modes import archives, decompose


class Controls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ref = comparison.load_reference(REFERENCE)
        cls.target = np.array(cls.ref["displacement_xz_m"])

    def test_all_archived_samples(self):
        saved = json.loads((HERE / "archives.json").read_text())
        run = archives()
        self.assertFalse(run["griffiths_slope_five_percent_closed"])
        self.assertFalse(run["p6_complete"])
        self.assertEqual(len(run["archived_cases"]), 4)
        for old, new in zip(
            saved["archived_cases"], run["archived_cases"], strict=True
        ):
            self.assertEqual(new["source_content_sha256"], old["source_content_sha256"])
            for key in (
                "relative_rms",
                "signed_scale_error",
                "relative_common_shape",
                "relative_depth_scatter",
                "best_possible_rms_under_uniform_scaling",
                "relative_components_xz",
            ):
                np.testing.assert_allclose(old[key], new[key], rtol=1e-12, atol=1e-15)
            self.assertEqual(new["five_percent_verdict"], "fail")
            self.assertEqual(new["top_nodes"][0]["node_id"], 100)
            self.assertGreater(new["best_possible_rms_under_uniform_scaling"], 0.13)
            raw = comparison.read(ROOT / new["source"])["native3d_u_xz_m"]
            # Independent least-squares fit, stacking all depths into one column.
            x = np.concatenate([np.ravel(raw[d]) for d in comparison.DEPTHS])[:, None]
            y = np.tile(self.target.ravel(), 3)
            c = np.linalg.lstsq(x, y, rcond=None)[0]
            self.assertAlmostEqual(
                np.linalg.norm(x @ c - y) / np.linalg.norm(y),
                new["best_possible_rms_under_uniform_scaling"],
                places=13,
            )

    def test_scale_and_depth_are_orthogonal(self):
        fields = {
            d: self.target * k
            for d, k in zip(comparison.DEPTHS, (0.9, 1.0, 1.1), strict=True)
        }
        item = decompose(self.ref, fields)
        self.assertAlmostEqual(item["signed_scale_error"], 0.0)
        self.assertAlmostEqual(item["relative_common_shape"], 0.0)
        self.assertAlmostEqual(item["relative_depth_scatter"], np.sqrt(0.02 / 3))
        self.assertEqual(item["five_percent_verdict"], "fail")
        out = decompose(self.ref, dict.fromkeys(comparison.DEPTHS, self.target * 0.75))
        self.assertAlmostEqual(out["signed_scale_error"], -0.25)
        self.assertAlmostEqual(out["best_possible_rms_under_uniform_scaling"], 0.0)
        self.assertEqual(out["five_percent_verdict"], "fail")

    def test_orthogonal_field_and_zero_field(self):
        rotated = self.target[:, ::-1].copy()
        rotated[:, 0] *= -1
        for field in [rotated, np.zeros_like(rotated)]:
            item = decompose(self.ref, dict.fromkeys(comparison.DEPTHS, field))
            self.assertAlmostEqual(item["best_possible_rms_under_uniform_scaling"], 1.0)
            self.assertAlmostEqual(item["signed_scale_error"], -1.0)

    def test_incomplete_or_nonfinite_data(self):
        for fields in [
            {},
            dict.fromkeys(comparison.DEPTHS, self.target[:-1]),
            dict.fromkeys(comparison.DEPTHS, np.full_like(self.target, np.nan)),
        ]:
            with self.assertRaises(ValueError):
                decompose(self.ref, fields)

    def test_new_coarse_solve_matches_the_earlier_field(self):
        directory = HERE / "xy1-ny1"
        samples = verify(directory)
        path = next(iter(comparison.ARCHIVES))
        prior = comparison.read(ROOT / path)
        self.assertEqual(samples, prior["native3d_u_xz_m"])
        level = comparison.read(directory / "level.json")
        self.assertEqual((level["accepted"], level["rejected"]), (56, 5))
        self.assertEqual(level["five_percent_verdict"], "fail")
        self.assertEqual(level["elements"], 1200)

    def test_independent_checks_cannot_be_dropped(self):
        directory = HERE / "xy1-ny1"
        level = comparison.read(directory / "level.json")
        for key in [
            "vtu_roundtrip",
            "raw_integration_point_roundtrip",
            "active_material_points",
            "independent_force_residual",
        ]:
            data = comparison.read(directory / "independent.json")
            if key in data:
                data[key] = "failed"
            else:
                data["frames"][1][key] = 1.0
            with self.assertRaises(ValueError):
                check_verifier(data, level)
        with tempfile.TemporaryDirectory() as tmp:
            copy = Path(tmp) / "copy"
            shutil.copytree(directory, copy)
            for name in ("level.json", "independent.json", "samples.json.gz"):
                path = copy / name
                original = path.read_bytes()
                path.write_bytes(original + b" ")
                with self.assertRaisesRegex(ValueError, "changed"):
                    verify(copy)
                path.write_bytes(original)

    def test_cutback_is_not_a_displacement_measurement(self):
        item = comparison.read(HERE / "xy2-cutback.json")
        self.assertIs(item["comparison_measured"], False)
        self.assertIs(item["complete"], False)
        self.assertIsNone(item["fs"]["failure_upper_bound"])
        self.assertIsNone(item["displacement_sample_relative_L2_per_depth"])
        self.assertIs(item["original_level"], True)
        self.assertEqual(item["five_percent_verdict"], "indeterminate")
        rows = item["attempts"]
        expected = (
            0.4716796875,
            1 / 8192,
            dict(accepted=27, gmres=5, newton=3, other=0),
        )
        self.assertEqual(check_path(rows, item["settings"]), expected)
        self.assertEqual(
            (item["progress"], item["next_increment"], item["counts"]), expected
        )
        for bad in (
            rows[:-1],
            rows[1:],
            rows + [rows[-1]],
            rows[:-1] + [dict(rows[-1], committed_state_unchanged_on_rejection=False)],
            [dict(rows[0], relative_force_residual=1.1e-8)] + rows[1:],
        ):
            with self.assertRaises(ValueError):
                check_path(bad, item["settings"])

    def test_diagnostic_only_changes_the_tangent_step(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d) / "prep"
            prepare(root, 1, REFERENCE)
            shutil.copytree(root / "xy2-ny1", root / H9)
            p = root / H9 / "case.json"
            with self.assertRaisesRegex(ValueError, "diagnostic change"):
                check_inputs(root, True)
            p.write_bytes(p.read_bytes().replace(b"1e-07", b"1e-09"))
            self.assertEqual(check_inputs(root, True)[1]["elements"], 4800)
            selected = select_level(root, H9)
            self.assertEqual(selected["files_sha256"]["case.json"], sha(p))
            self.assertEqual(selected["folder"], H9)
            self.assertNotEqual(
                selected["files_sha256"]["case.json"],
                sha(root / "xy2-ny1" / "case.json"),
            )
            with self.assertRaisesRegex(ValueError, "not a pinned mesh level"):
                distinct_inputs(root, H9)
            p.write_bytes(p.read_bytes().replace(b"1e-08", b"1e-07"))
            with self.assertRaisesRegex(ValueError, "diagnostic change"):
                check_inputs(root, True)
            with self.assertRaisesRegex(ValueError, "diagnostic change"):
                select_level(root, H9)

    def test_h9_stays_out_of_the_pinned_mesh_series(self):
        row = dict(folder=H9, **diagnostic_metadata(H9))
        check_diagnostic_tag(row)
        for key in ("source_level", "original_level", "tangent_perturbation"):
            with self.assertRaisesRegex(ValueError, "unlabelled"):
                check_diagnostic_tag({k: v for k, v in row.items() if k != key})
        for changed in (
            dict(original_level=True),
            dict(folder="xy2-ny1"),
            dict(tangent_perturbation=1e-7),
        ):
            with self.assertRaises(ValueError):
                check_diagnostic_tag(row | changed)

    def test_preparation_is_pinned_across_levels(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "new"
            prepare(root, 1, REFERENCE)
            self.assertEqual(distinct_inputs(root, "xy1-ny1")["elements"], 1200)
            case = root / "xy4-ny1" / "case.json"
            original = case.read_bytes()
            case.write_bytes(original + b" ")
            with self.assertRaisesRegex(ValueError, "prepared file changed"):
                distinct_inputs(root, "xy1-ny1")
            case.write_bytes(original)
            manifest = root / "preparation.json"
            doc = json.loads(manifest.read_text())
            doc["material_reduction_factor"] = 1.0
            manifest.write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError, "preparation changed"):
                distinct_inputs(root, "xy1-ny1")


if __name__ == "__main__":
    unittest.main()
