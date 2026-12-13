import copy
import unittest

from boundary_options import options
from boundary_reaction import CANDIDATE, OLD
from boundary_report import LABELS, PAGE, SOURCE, STAGES, extract, payload, render
from recontact_floor import changed, same_prefix
from uniform import HERE, LEVELS, read, sha


class ContactOptionsReport(unittest.TestCase):
    def test_all_scores_and_retained_failure(self):
        data = payload()
        self.assertEqual(PAGE.read_bytes(), render(data))
        self.assertEqual(len(data["versions"]), 9)
        self.assertEqual(
            [v["passed"] for v in data["versions"]],
            [147, 152, 153, 151, 153, 139, 142, 144, 154],
        )
        self.assertEqual(
            [v["common"] for v in data["versions"]], [22] * 5 + [21, 22, 22, 22]
        )
        self.assertFalse(data["versions"][5]["cells"][10][-1]["pass"])
        self.assertFalse(data["versions"][4]["cells"][13][2]["pass"])
        for file, version in zip(SOURCE, data["versions"], strict=True):
            archive = read(file)
            self.assertEqual(version["sha256"], sha(file))
            for n, costs in zip(LEVELS, version["trials"], strict=True):
                raw = archive["levels"][str(n)]
                self.assertEqual(len(costs), len(STAGES) + 1)
                self.assertEqual(
                    costs[-1], [raw["attempts"], raw["attempts"] - raw["accepted"]]
                )
                for record, (attempts, rejected) in zip(
                    raw["stages"], costs[:-1], strict=True
                ):
                    self.assertEqual(attempts, record["attempts"])
                    self.assertEqual(rejected, record["attempts"] - record["accepted"])
        seen = []
        for field, line in zip(LABELS, data["versions"][2]["cells"], strict=True):
            self.assertEqual(len(line), 8)
            for stage, score in zip(STAGES, line[:-1], strict=True):
                if not score["pass"]:
                    seen.append((field, stage))
        self.assertEqual(seen, [("reaction", "recontact")])
        self.assertEqual(
            [f.name for f in SOURCE], [v["source"] for v in data["versions"]]
        )

    def test_reject_label_or_field_changes_and_escape_json(self):
        candidate = read(CANDIDATE)
        candidate["fields"]["reaction"]["by_stage"]["recontact"]["meets"] = True
        with self.assertRaisesRegex(ValueError, "different verdict"):
            extract(candidate)
        hostile = "</script><script>attack"
        self.assertNotIn(hostile.encode(), render({"label": hostile}))

    def test_published_margins_exactly_reconstruct(self):
        src = read(CANDIDATE)
        data = read(HERE / "boundary-reaction.json")
        self.assertEqual(data["study_sha256"], sha(CANDIDATE))
        self.assertEqual(data["prior_sha256"], sha(OLD))
        self.assertEqual(
            data["metrics"]["after"], src["fields"]["reaction"]["by_stage"]["recontact"]
        )
        self.assertEqual(
            data["first_changed_reaction_sample"],
            {"256": None, "512": None, "1024": 234},
        )
        num = data["integer_numerators"]
        for k, values in num.items():
            start, end = int(values["before"]), int(values["after"])
            parts = {level: int(v) for level, v in values["by_level"].items()}
            self.assertEqual(parts["256"], 0)
            self.assertEqual(parts["512"], 0)
            self.assertEqual(end - start, sum(parts.values()))
            for m in ("before", "after"):
                unit = 1 << data["denominator_power_of_two"]
                self.assertEqual(
                    int(values[m]) * 10**12 / unit,
                    data["margin_millinewton_squared"][k][m],
                )
        self.assertLess(int(num["all"]["after"]), int(num["all"]["before"]))
        self.assertLess(int(num["all"]["before"]), 0)
        for m in ("before", "after"):
            self.assertEqual(
                int(num["all"][m]),
                sum(int(num[k][m]) for k in ("open", "closing", "closed")),
            )

    def test_settled_prefix_and_original_tolerances(self):
        r = read(CANDIDATE)
        self.assertEqual(r["control"], read(HERE / "boundary-control.json"))
        for n in LEVELS:
            base = r["levels"][str(n)]
            self.assertTrue(base["complete"])
            self.assertEqual(base["fields"]["count"], 1792)
            self.assertEqual(
                base["closing_audit"]["boundary_minima"], {"open": 1 / (262144 * n)}
            )
            for s in base["stages"]:
                self.assertLessEqual(s["attempts"], 1787)
                self.assertLessEqual(s["max_force"], 1e-10)
                self.assertLessEqual(s["max_slip_ratio"], 1.0)
                self.assertLessEqual(s["max_work_ratio"], 1.0)
            change = r["comparisons"][str(n)]["quarter"]
            self.assertEqual(
                {
                    k
                    for k, v in change["changed_fields_by_stage"].items()
                    if set(v) & set(STAGES[:3])
                },
                {"void"},
            )
            cutoff = change["trials"]["recontact"]["first_different_trial"]
            self.assertEqual(cutoff, 1061 if n == 1024 else None)
            self.assertTrue(
                all(
                    change["trials"][k]["first_different_trial"] is None
                    for k in STAGES[:3]
                )
            )

    def test_next_comparison_has_one_input_change(self):
        for n in LEVELS:
            case = changed(n)
            entry = case["settings"]["boundary_refinements"].pop("recontact")
            self.assertEqual(entry, {"minimum_contact_substeps": n // 16})
            self.assertEqual(case, options(n, reduced=True))
        result = {
            "trials": {s: {"first_different_trial": None} for s in STAGES},
            "changed_fields_by_stage": {"void": ["recontact"]},
        }
        same_prefix(result)
        corrupt = copy.deepcopy(result)
        corrupt["trials"]["open"]["first_different_trial"] = 1
        with self.assertRaisesRegex(ValueError, "earlier trials"):
            same_prefix(corrupt)
        result["changed_fields_by_stage"]["void"].append("shear")
        with self.assertRaisesRegex(ValueError, "earlier field"):
            same_prefix(result)
