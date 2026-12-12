"""Recompute the endpoint integrals' differences in the three offline reports."""

import hashlib
import json
import math
import unittest

from series import HERE, NAMES, inputs, load, sha, setting


def report(name):
    html = (HERE / f"{name}.html").read_text(encoding="utf-8")
    return json.loads(html.split('id="data">')[1].split("</script>")[0])


class Series(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = load(HERE / "series.json")
        cls.cases = cls.data["cases"]

    def test_retained_series(self):
        self.assertEqual(
            set(self.cases), {g + "-" + n for g, ns in NAMES.items() for n in ns}
        )
        self.assertEqual(len(self.cases), 15)
        for group, names in NAMES.items():
            data = report(group)
            self.assertEqual(data["solver_binary_sha256"], self.data["solver_sha256"])
            self.assertEqual(data["reference"], 0)
            for name, row in zip(names, data["runs"], strict=True):
                key = group + "-" + name
                meta = self.cases[key]
                self.assertEqual(meta["sha256"], row["sha256"])
                self.assertEqual(row["points"], meta["points"])
                self.assertEqual(len(row["frames"]), meta["frames"])
                _, _, case = setting(group, name)
                case_hash = hashlib.sha256(
                    (json.dumps(case, indent=2) + "\n").encode()
                ).hexdigest()
                self.assertEqual(case_hash, meta["case_sha256"])
                kind, order = name.split("-")
                self.assertEqual(row["default_rule"], kind == "legacy")
                self.assertEqual(
                    row["rule"],
                    dict(kind="duffy" if kind == "legacy" else kind, order=int(order)),
                )
                self.assertEqual(
                    row["points"], int(order) ** 2 * (6 if kind == "symmetric" else 2)
                )
                self.assertTrue(row["same_schedule"])
                self.assertEqual(
                    (row["accepted"], row["rejected"]),
                    {"wet": (28, 3), "partial": (20, 0), "tip": (8, 0)}[group],
                )
                if group == "partial":
                    self.assertEqual(meta["audit"], "generation roundtrip only")
                    self.assertNotIn("max_force", meta)
                else:
                    self.assertLess(meta["max_force"], 1e-8)
                    if group == "wet":
                        self.assertLess(
                            meta["maximum_physical_load_component_error_kn"], 1e-9
                        )
                        self.assertLess(
                            meta["maximum_exported_pressure_difference_kpa"], 1e-9
                        )

    def test_area_and_signed_integral_norms(self):
        for group in NAMES:
            data = report(group)
            reference = data["runs"][0]["frames"]
            for row in data["runs"]:
                pairs = []
                for i, (a, b) in enumerate(zip(row["frames"], reference, strict=True)):
                    self.assertEqual(a["name"], b["name"])
                    self.assertLess(a["relative_force"], 1e-8)
                    x, y = (frame["metrics"][0] for frame in (a, b))
                    self.assertAlmostEqual(
                        x["active_m2"],
                        sum(x[k + "_m2"] for k in ("open", "stick", "slip")),
                        places=12,
                    )
                    self.assertAlmostEqual(
                        x["active_m2"],
                        [0, 1, 0, 0, 0.5][i] if group == "partial" else 1.0,
                        places=12,
                    )
                    if x["active_m2"] == 0:
                        self.assertIsNone(x["signed_m3"])
                        self.assertIsNone(x["mean_pressure_kpa"])
                        continue
                    self.assertAlmostEqual(
                        x["mean_pressure_kpa"] * x["active_m2"],
                        x["pressure_integral_kn"],
                        places=12,
                    )
                    pairs.extend(zip(x["signed_m3"], y["signed_m3"], strict=True))
                difference = math.hypot(*(x - y for x, y in pairs))
                baseline = math.hypot(*(y for _, y in pairs))
                observed = row["signed_integral_m3"][0]
                self.assertAlmostEqual(observed["norm"], difference, places=17)
                self.assertAlmostEqual(observed["reference_norm"], baseline, places=17)
                self.assertAlmostEqual(
                    observed["relative"], difference / baseline, places=14
                )

    def test_signed_integral_nonmonotonicity(self):
        rows = dict(zip(NAMES["wet"], report("wet")["runs"], strict=True))
        ratios = {k: r["signed_integral_m3"][0]["relative"] for k, r in rows.items()}
        self.assertGreater(ratios["symmetric-6"], 1e-3)
        self.assertLess(ratios["symmetric-4"], ratios["symmetric-6"])
        self.assertLess(ratios["symmetric-16"], ratios["symmetric-8"])
        self.assertLess(
            rows["symmetric-6"]["displacement_m"]["relative"],
            rows["symmetric-4"]["displacement_m"]["relative"],
        )
        self.assertLess(ratios["duffy-24"], ratios["symmetric-16"])

    def test_default_rule_matches_previous_release(self):
        old = load(HERE.with_name("2026-12-12-mc-tangent") / "after.json")
        self.assertNotEqual(old["solver_sha256"], self.data["solver_sha256"])
        for group in ("wet", "partial"):
            self.assertEqual(
                self.cases[group + "-legacy-4"]["stable_sha256"],
                old["cases"][group]["stable_sha256"],
            )

    def test_restart_identities(self):
        for name, stages in (
            ("wet-duffy-8", ["shear", "reverse"]),
            ("wet-symmetric-8", ["recontact", "reload"]),
            ("partial-symmetric-4", ["death", "partial_rebirth"]),
        ):
            group = name.split("-")[0]
            mesh, ground, _ = inputs(group)
            series = self.cases[name]
            data = load(HERE / f"{name}-restart.json")
            self.assertEqual(
                data["inputs_sha256"],
                dict(
                    solver=self.data["solver_sha256"],
                    mesh=sha(mesh),
                    ground=sha(ground),
                    stages=series["case_sha256"],
                    result=series["sha256"],
                ),
            )
            self.assertEqual(data["points"], series["points"])
            self.assertEqual(data["frames"], series["frames"])
            for stage, row in zip(stages, data["restarts"], strict=True):
                self.assertEqual(row["stage"], stage)
                self.assertEqual(row["progress"], 0.5)
                self.assertTrue(row["exact_except_elapsed_seconds"])
                self.assertEqual(row["rejected_changes"], ["kind", "order"])


if __name__ == "__main__":
    unittest.main()
