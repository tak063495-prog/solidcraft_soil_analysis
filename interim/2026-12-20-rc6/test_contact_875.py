"""Validate both force directions, slip enclosures and early history terms."""

import json
import unittest
from pathlib import Path

from compare_feedback import chain_to, compare, records, verified
from feedback_857 import merge
from slip_space import interval

HERE = Path(__file__).resolve().parent


class Contact(unittest.TestCase):
    def test_corrections(self):
        history, head = chain_to(875)
        info = history[875]
        self.assertEqual(info["prior"], chain_to(874)[1])
        self.assertEqual(records(876)[2], head)
        for key, expected in (("plus", 95525781), ("minus", 95527854)):
            side = info["sides"][key]
            self.assertEqual(len(side["correction"]), 600)
            self.assertEqual(side["after"]["upper"], expected)
            self.assertLess(expected, 10**8)
            self.assertEqual(side["after"]["depth"], 15)
            self.assertLess(side["factor_ppb"], 10**9)
            self.assertLessEqual(
                side["change_upper"] + side["corrected_error_upper"], 10**9
            )

    def test_slip_bounds(self):
        report = json.loads((HERE / "slip.json").read_bytes())
        self.assertEqual(report["chain"], chain_to(875)[1])
        self.assertEqual(len(report["failures"]), 1)
        self.assertEqual(report["failures"][0]["step"], 864)
        for groups in report["sides"].values():
            self.assertEqual(set(groups), {"p8", "4", "5", "6"})
            for group in groups.values():
                self.assertEqual(
                    [v["step"] for v in group["endpoints"]], list(range(858, 876))
                )
                for row in group["endpoints"]:
                    self.assertEqual(interval(*row["squares"]), row["field"])
                    self.assertEqual(interval(*row["signed_squares"]), row["signed"])
            self.assertEqual(groups["5"]["endpoints"][-1]["field"]["upper_ppb"], 18527)

    def test_longer_feedback(self):
        self.assertEqual(
            compare(), {"plus": [89038157, 88766751], "minus": [89043474, 88772057]}
        )
        path, _, _, _, _ = records(876)
        data = verified(json.loads(path.read_bytes()), 876)
        for row in data.values():
            self.assertNotIn("after", row)
            self.assertEqual(
                [v["step"] for v in row["feedback"]["terms"]], list(range(846, 876))
            )

    def test_reject_tampered_early_term(self):
        path, _, _, file, _ = records(876)
        for key in ("factor_ppb", "scaled", "step"):
            data = json.loads(file.read_bytes())
            term = data["minus"]["terms"][0]
            if key == "scaled":
                term[key][0] += 1
            else:
                term[key] = 10**9
            with self.assertRaises(ValueError):
                merge(json.loads(path.read_bytes()), data, 876)
