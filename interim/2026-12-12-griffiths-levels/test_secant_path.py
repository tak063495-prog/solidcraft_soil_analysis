import unittest

from secant_path import BASE, HERE, SECANT, accepted, read, sha, verify


def trial(a, b):
    return {
        "stage": "geostatic_equilibration",
        "progress_from": a,
        "progress_to": b,
        "accepted": True,
        "newton_iterations": 1,
        "relative_force_residual": 1e-9,
        "linear_solves": [{"iterations": 6, "true_relative_residual": 8e-11}],
    }


class SecantPath(unittest.TestCase):
    def test_full_gravity_is_independently_verified_but_above_five_percent(self):
        root = HERE / SECANT
        verify(root)
        level = read(root / "level.json")
        source = read(root / "source.json")
        path = read(HERE / "secant-full.json")
        self.assertEqual(sha(root / "level.json"), source["level_sha256"])
        self.assertEqual(source["result_sha256"], path["diagnostic_sha256"])
        self.assertEqual(source["job_id"], read(HERE / "secant-input.json")["job_id"])
        self.assertEqual(
            path["original_result_sha256"],
            read(BASE / "level.json")["files_sha256"]["result.json"],
        )
        self.assertTrue(path["complete"] and level["independent_audit_passed"])
        self.assertEqual(path["progress"], 1.0)
        self.assertEqual(path["five_percent_verdict"], "fail")
        self.assertFalse(path["same_accepted_coordinates"])
        self.assertEqual(path["fields"]["last_return"]["count"], 32400)
        self.assertEqual(path["fields"]["last_return"]["mismatches"], 342)
        previous = read(HERE / "secant-through-94.json")
        for key, n, rejections, cost in (
            ("original", 56, 5, (828, 383451)),
            ("secant", 41, 4, (558, 225391)),
        ):
            trace = path[key]
            self.assertEqual(trace["rows"][:32], previous[key]["rows"])
            self.assertEqual(
                (len(trace["rows"]), len(trace["rejections"])), (n, rejections)
            )
            self.assertEqual((trace["corrections"], trace["iterations"]), cost)

    def test_cost_only_counts_verified_accepted_trials(self):
        rejected = trial(0, 0.5) | {
            "accepted": False,
            "committed_state_unchanged_on_rejection": True,
        }
        step = trial(0, 0.25)
        rows = [rejected, step, trial(0.25, 0.5)]
        path = accepted(rows, 0.25)
        self.assertEqual(path["rejections"], [[0, 0.5]])
        self.assertEqual((path["corrections"], path["iterations"]), (1, 6))
        with self.assertRaises(ValueError):
            accepted(rows, 0.35)
        with self.assertRaises(ValueError):
            accepted(
                [rejected | {"committed_state_unchanged_on_rejection": False}, step],
                0.25,
            )
        for change in (
            {"progress_from": 0.1},
            {"newton_iterations": 2},
            {"relative_force_residual": 1.5e-8},
            {"linear_solves": [{"iterations": 1, "true_relative_residual": 1.1e-10}]},
        ):
            with self.assertRaises(ValueError):
                accepted([step | change], 0.25)

    def test_two_cutbacks_and_subsequent_accepted_steps(self):
        early = read(HERE / "secant-through-75.json")
        late = read(HERE / "secant-through-94.json")
        self.assertEqual(late["progress"], 0.9453125)
        self.assertEqual(late["five_percent_verdict"], "indeterminate")
        self.assertTrue(late["same_accepted_coordinates"])
        for key, newton, gmres in (("original", 417, 117114), ("secant", 370, 103396)):
            s = late[key]
            self.assertEqual(s["rejections"], [[0.90625, 0.9375], [0.9375, 0.953125]])
            self.assertEqual(len(s["rows"]), 32)
            self.assertEqual(s["rows"][:24], early[key]["rows"])
            self.assertEqual(s["corrections"], newton)
            self.assertEqual(s["iterations"], gmres)
            self.assertEqual(sum(x["newton"] for x in s["rows"]), newton)
            self.assertEqual(sum(x["gmres"] for x in s["rows"]), gmres)

    def test_through_75(self):
        result = read(HERE / "secant-through-75.json")
        self.assertFalse(result["complete"])
        self.assertEqual(result["five_percent_verdict"], "indeterminate")
        self.assertEqual(
            result["original_result_sha256"],
            read(HERE / "xy1-ny1/level.json")["files_sha256"]["result.json"],
        )
        self.assertEqual(result["progress"], 0.75)
        self.assertTrue(result["same_accepted_coordinates"])
        for name, corrections, iterations in [
            ("original", 234, 55177),
            ("secant", 212, 49967),
        ]:
            data = result[name]
            self.assertEqual(data["rejections"], [])
            rows = data["rows"]
            self.assertEqual(
                [r["progress"] for r in rows], [i / 32 for i in range(1, 25)]
            )
            self.assertEqual(data["corrections"], sum(r["newton"] for r in rows))
            self.assertEqual(data["iterations"], sum(r["gmres"] for r in rows))
            self.assertEqual(
                (data["corrections"], data["iterations"]), (corrections, iterations)
            )
            for row in rows:
                self.assertLessEqual(row["force"], 1e-8)
                self.assertIs(row["max_linear"] is None, row["newton"] == 0)
                self.assertLessEqual(row["max_linear"] or 0.0, 1e-10)
