"""Validate both force directions, slip enclosures and early history terms."""

import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "2026-12-20-rc6"))
from compare_feedback import chain_to, records, verified
from feedback_857 import merge
from slip_space import interval

HERE = Path(__file__).resolve().parent


class Contact(unittest.TestCase):
    def test_corrections(self):
        history, head = chain_to(876)
        info = history[876]
        self.assertEqual(info["prior"], chain_to(875)[1])
        self.assertEqual(records(877)[2], head)
        for key, expected in (("plus", 98465374), ("minus", 98470937)):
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
        self.assertEqual(report["chain"], chain_to(876)[1])
        self.assertEqual(len(report["failures"]), 1)
        self.assertEqual(report["failures"][0]["step"], 864)
        for groups in report["sides"].values():
            self.assertEqual(set(groups), {"p8", "4", "5", "6"})
            for group in groups.values():
                self.assertEqual(
                    [v["step"] for v in group["endpoints"]], list(range(858, 877))
                )
                for row in group["endpoints"]:
                    self.assertEqual(interval(*row["squares"]), row["field"])
                    self.assertEqual(interval(*row["signed_squares"]), row["signed"])
            self.assertEqual(groups["5"]["endpoints"][-1]["field"]["upper_ppb"], 20650)

    def test_longer_feedback(self):
        self.assertEqual(records(877)[2], chain_to(876)[1])
        path, _, _, _, _ = records(877)
        data = verified(json.loads(path.read_bytes()), 877)
        self.assertEqual(
            {k: v["history_upper"] for k, v in data.items()},
            {"plus": 94449764, "minus": 94455394},
        )
        for row in data.values():
            self.assertNotIn("after", row)
            self.assertEqual(
                [v["step"] for v in row["feedback"]["terms"]], list(range(846, 877))
            )

    def test_history_projection(self):
        from history_loads import analyze, shares

        for row in analyze(877).values():
            parts = row["parts"]
            self.assertEqual(list(parts), list(range(831, 877)))
            self.assertEqual(sum(parts.values()), 1)
            self.assertEqual(max(parts, key=parts.get), 876)
            self.assertAlmostEqual(
                float(sum(parts[j] for j in range(872, 877))), 0.30367, places=4
            )
        for bad in ([[0] * 25], [[1] * 24], [[-1] * 25], [[1.5] * 25]):
            with self.assertRaises(ValueError):
                shares(bad)

    def test_reject_tampered_early_term(self):
        path, _, _, file, _ = records(877)
        for key in ("factor_ppb", "scaled", "step"):
            data = json.loads(file.read_bytes())
            term = data["minus"]["terms"][0]
            if key == "scaled":
                term[key][0] += 1
            else:
                term[key] = 10**9
            with self.assertRaises(ValueError):
                merge(json.loads(path.read_bytes()), data, 877)
