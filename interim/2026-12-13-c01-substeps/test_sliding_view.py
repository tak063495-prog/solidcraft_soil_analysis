"""Do not change the historical six paths when adding the new triplets."""

import copy
import unittest

from loading_view import NAMES, catalog, read, render, sha
from loading_view import PAGE as PRIOR
from sliding_view import OLD, PAGE, expanded


class SlidingView(unittest.TestCase):
    def test_both_pages_and_payloads(self):
        data = expanded()
        previous = catalog(read(OLD))
        self.assertEqual(PRIOR.read_bytes(), render(previous))
        self.assertEqual(
            sha(PRIOR),
            "4cc90563110e292a50e91bbabc1441bab0acc96c105f70d0083d39fbe7f3533e",
        )
        self.assertEqual(list(data["cases"]), [*NAMES, "uniform", "restored"])
        self.assertEqual(PAGE.read_bytes(), render(data))
        self.assertEqual({m: data["cases"][m] for m in NAMES}, previous["cases"])
        for key in ("uniform", "restored"):
            case = data["cases"][key]
            self.assertEqual(len(case["gaps"]), 8)
            self.assertEqual(case["smaller"], sum(g[6] for g in case["gaps"]))
            self.assertEqual(
                case["candidate"], case["smaller"] == 8 and not case["failures"]
            )
            self.assertEqual(
                len(case["failures"]), 176 - case["passed"] - case["common"]
            )
        bad = copy.deepcopy(data)
        bad["notes"].pop("uniform")
        with self.assertRaisesRegex(ValueError, "extra cases"):
            render(bad)
