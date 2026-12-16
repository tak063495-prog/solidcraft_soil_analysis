"""Cross-check the compact releases without regenerating the large jobs."""

import hashlib
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from fingerprint import fingerprint
from graded import HERE, mesh
from rotation import check, generate

# isort: split
from limit_proof import inspect

ART = HERE / "data"


def read(name):
    return json.loads((ART / name).read_bytes())


class Archives(unittest.TestCase):
    def test_cell_inputs(self):
        root = HERE.parents[1] / "examples"
        for key, model in [
            ("corner", "nc-cell-t1536-corner-mesh"),
            ("balanced", "nc-cell-t2592-balanced-mesh"),
        ]:
            for path, part in zip(
                (model, "ground-nc-cell", "stages-nc-cell-refined"),
                mesh(key),
                strict=True,
            ):
                self.assertEqual(
                    json.loads((root / (path + ".json")).read_bytes()), part
                )

    def test_reproducibility(self):
        cases = read("cells.json")["results"]
        signatures = read("numerical.json")
        self.assertEqual(set(cases), set(signatures))
        for key, expected in signatures.items():
            self.assertEqual(expected["artifact_sha256"], cases[key]["artifact"])
            self.assertRegex(expected["numerical_sha256"], r"^[0-9a-f]{64}$")
            self.assertGreater(expected["timings"], 0)

    def test_elapsed_does_not_mask_numerical_changes(self):
        with TemporaryDirectory() as root:
            path = Path(root) / "result.json"
            before = b" " * (2**20 - 10) + b'"elapsed_seconds": '

            def create(t, x):
                path.write_bytes(before + t + b',\n  "displacement": ' + x + b"\n")
                return fingerprint(path)

            first = create(b"0.022", b"1")
            second = create(b"1.83e-4", b"1")
            self.assertNotEqual(first["artifact_sha256"], second["artifact_sha256"])
            self.assertEqual(first["numerical_sha256"], second["numerical_sha256"])
            self.assertNotEqual(
                second["numerical_sha256"], create(b"0.022", b"2")["numerical_sha256"]
            )
            with self.assertRaises(ValueError):
                create(b"null", b"1")

    def test_stages(self):
        data = read("cells.json")
        cases = data["results"]
        self.assertEqual(len(cases), 11)
        self.assertEqual(set(data["comparisons"]), set(cases) - {"reference", "192"})
        for label, case in cases.items():
            self.assertEqual(len(case["stages"]), 4)
            for stage, frame, expected, load in zip(
                case["stages"],
                case["frames"],
                ("geostatic_equilibration", "load", "unload", "excavate_upper"),
                (120, 125, 120, 110),
                strict=True,
            ):
                self.assertEqual(stage["accepted_progress"], 1.0)
                self.assertEqual(stage["name"], expected)
                self.assertEqual(
                    frame["name"],
                    "initial_equilibrated"
                    if stage["name"] == "geostatic_equilibration"
                    else stage["name"],
                )
                self.assertLess(frame["force"], 1e-10)
                self.assertGreater(frame["min_j_bound"], 0.0)
                self.assertAlmostEqual(frame["reaction_kn"][2], load, delta=1e-6)
            if label in data["comparisons"]:
                pair = data["comparisons"][label]
                self.assertEqual(
                    pair["artifacts"],
                    [case["artifact"], cases["reference"]["artifact"]],
                )
                self.assertEqual(len(pair["stages"]), 4)
        for small, other in [("corner", "old"), ("balanced", "2592")]:
            for x, y in zip(
                data["comparisons"][small]["stages"],
                data["comparisons"][other]["stages"],
                strict=True,
            ):
                self.assertLess(x["relative_l2"], y["relative_l2"])
                self.assertLess(x["max_nm"], y["min_nm"])
                self.assertLess(x["seam"]["upper_nm"], y["seam"]["lower_nm"])

    def test_slope(self):
        data = read("slope.json")
        self.assertEqual(inspect(ART / data["static"]["file"]), data["static"])
        self.assertEqual(check(generate()), data["rotation"])
        self.assertEqual(
            (data["static"]["F"], data["rotation"]["factor_milli"]), (1.375, 1398)
        )
        paths = data["paths"]
        self.assertEqual(len(paths), 12)
        self.assertEqual(sum(len(p["history"]) for p in paths.values()), 586)
        self.assertEqual(paths["back60"]["history"][-1][0], 0.9908447265625)
        self.assertEqual(paths["rt65k73"]["history"][-1][:2], [1, 1.338194225043])
        for path in paths.values():
            rust = path["rust"]
            self.assertLess(rust["relative_free_residual"], 1e-9)
            self.assertLess(rust["stress_error_kpa"], 1e-8)
            self.assertLess(rust["reaction_error_kn"], 1e-6)
            self.assertEqual(rust["increments"], len(path["history"]))
            g, f = 0, 1 if path["mode"] == "reduction" else 1.35
            for load, factor, peak, err in path["history"]:
                self.assertTrue(
                    (g < load <= 1 and f == factor) or (g == load == 1 and f < factor)
                )
                self.assertTrue(peak > 0 and 0 <= err < 1.0e-9)
                g, f = load, factor
            self.assertEqual(g, rust["progress"])
            if g < 1 or path["mode"] == "reduction":
                self.assertNotIn("relative_l2", path)

    def test_failed_steps(self):
        evidence = read("rejected.json")
        slope = read("slope.json")["paths"]
        for path, point in [("back60", 3591), ("rt65k73", 560)]:
            for suffix, count in [("", 12), ("_extended", 28)]:
                row = evidence[path + suffix]
                self.assertEqual(row["source"], slope[path]["sha256"])
                self.assertEqual(row["backtracks"], count)
                self.assertEqual(row["stop"], "line_search")
                last = row["trace"][-1]
                self.assertEqual(len(last["trials"]), count)
                self.assertGreater(min(last["trials"]), last["residual"])
                self.assertGreater(last["residual"], 1e-9)
                self.assertEqual(max(r["invalid_tension"] for r in row["trace"]), 0)
                if suffix:
                    c = row["contrast"]
                    self.assertEqual((c["element"], c["point"]), (point, 0))
                    self.assertEqual(c["elastic"], [False, True])
                    self.assertLess(c["next_kpa"], 1e-5)
                    self.assertLess(c["yield_slopes_kpa"][0], 0)
                    self.assertGreater(c["yield_slopes_kpa"][1], 0)
                    self.assertLess(c["local_det_ratio"], 0)
                    a, b, d = c["signs"]
                    self.assertEqual(b, d)
                    self.assertEqual(a, -b)

    def test_contact(self):
        summary = read("contact.json")
        self.assertEqual(set(summary), {"plus", "minus"})
        for side, report in summary.items():
            file = ART / (side + ".csv")
            self.assertEqual(
                hashlib.sha256(file.read_bytes()).hexdigest(), report["csv_sha256"]
            )
            data = np.loadtxt(file, delimiter=",", skiprows=1)
            self.assertEqual(data.shape, (4156, 7))
            np.testing.assert_array_equal(data[:, 0], np.arange(1, 4157))
            self.assertTrue(np.isfinite(data).all() and np.min(data) >= 0)
            for i, key in enumerate(("6_7", "6_8", "7_8"), 1):
                metrics = report["comparisons"][key]["nodal_nm"]
                self.assertEqual(metrics["increment"], np.argmax(data[:, i]) + 1)
                self.assertAlmostEqual(
                    metrics["maximum"], np.max(data[:, i]), delta=1.0e-12
                )
            self.assertLess(data[:, 3].max(), data[:, 2].max())
            normal = read(side + ".normal.json")
            src = HERE.parent / "2026-12-12-contact-trace/normal_partial.rs"
            self.assertEqual(
                hashlib.sha256(src.read_bytes()).hexdigest(), normal["source"]
            )
            for i, key in enumerate(("seven", "eight"), 4):
                self.assertAlmostEqual(
                    report[key]["max_residual"], data[:, i].max(), delta=1e-21
                )
                self.assertEqual(report[key]["sha256"], normal[key]["sha256"])
                self.assertEqual(
                    normal[key]["classes"],
                    {"compression": 2929, "open": 1045, "partial": 182},
                )
                self.assertEqual(normal[key]["below"], 4156)
                self.assertLess(normal[key]["max_ratio_atto"], 10**8)


if __name__ == "__main__":
    unittest.main()
