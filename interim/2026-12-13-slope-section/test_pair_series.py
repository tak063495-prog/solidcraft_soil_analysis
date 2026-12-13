"""Regression checks for the offline common-gravity viewer."""

import copy
import json
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "scripts"))
import slope_pair as pair


class Series(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = (HERE / "recheck-71875.html").read_bytes()
        cls.data = json.loads(cls.raw.split(b'id="data">')[1].split(b"</script>")[0])

    def test_all_archived_fields(self):
        folder = HERE.with_name("2026-12-12-griffiths-levels")
        first = self.data
        combined = {k: v for k, v in first.items() if k != "later"}
        for i, (stage, code) in enumerate(
            zip(
                [first, *first["later"]],
                ("25", "46875", "53125", "65625", "71875"),
                strict=True,
            )
        ):
            summary = json.loads(
                (folder / f"recheck-r500-pair-{code}.json").read_bytes()
            )
            self.assertEqual(stage["summary"], summary)
            self.assertEqual(
                sum(stage["changed"]), summary["last_return_differences"]["count"]
            )
            self.assertEqual(len(stage["changed"]), 4800)
            for field, (values, indices) in zip(
                ("displacement_mm", "plastic_microstrain", "effective_stress_kpa"),
                stage["peaks"],
                strict=True,
            ):
                self.assertEqual((len(values), len(indices)), (4800, 4800))
                self.assertAlmostEqual(
                    max(values), summary[field]["largest_difference"]["norm"]
                )
            if i:
                pair.attach_comparison(combined, stage | {"view": first["view"]})
        self.assertEqual(pair.render(combined), self.raw)

    def test_out_of_order_changed_mesh_and_job(self):
        data = self.data
        for change in (
            "load",
            "job",
            "generation",
            "accepted",
            "view",
            "solver_sha256",
            "settings",
        ):
            with self.subTest(change=change):
                base = {k: v for k, v in data.items() if k != "later"}
                nxt = data["later"][0] | {
                    "view": data["view"],
                    "summary": copy.deepcopy(data["later"][0]["summary"]),
                }
                if change == "load":
                    nxt["summary"]["progress"] = base["summary"]["progress"]
                elif change == "view":
                    nxt["view"] = {}
                else:
                    nxt["summary"]["candidate"][change] = 0
                with self.assertRaises(ValueError):
                    pair.attach_comparison(base, nxt)
                self.assertNotIn("later", base)
