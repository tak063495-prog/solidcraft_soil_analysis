"""Protect C-01 stage comparisons, including negative tradeoffs."""

import unittest
from unittest.mock import patch

from opening_matrix import (
    HERE,
    LABELS,
    PAGE,
    checked_score,
    data,
    pair,
    read,
    render,
    verified,
)


class MatrixTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.info = data()

    def test_page_rebuild(self):
        self.assertEqual(PAGE.read_bytes(), render(self.info))
        self.assertNotIn(b"@@DATA@@", PAGE.read_bytes())
        self.assertIn(b"\\u003c/script>", render({"name": "</script>"}))

    def test_scope(self):
        self.assertEqual(
            [r["id"] for r in self.info["routes"]],
            [
                "partial",
                "opening-75",
                "opening-80",
                "opening-90",
                "original",
                "alternate",
            ],
        )
        for route in self.info["routes"]:
            for method in route["methods"]:
                self.assertEqual((method["common"], method["passed"]), (22, 154))
                self.assertEqual(len(method["cells"]), 22)
                self.assertEqual([len(row) for row in method["cells"]], [8] * 22)
                self.assertEqual([len(row) for row in method["trials"]], [8] * 3)

    def test_tradeoffs(self):
        for route in self.info["routes"]:
            a, b = route["methods"]
            for key in ("coarse_norm", "fine_norm"):
                for field in ("reaction", "plastic_dissipation"):
                    i = list(LABELS).index(field)
                    d = [b["cells"][i][j][key] - a["cells"][i][j][key] for j in (3, 7)]
                    self.assertLess(d[1], 0)
                    if field == "reaction":
                        self.assertLess(d[0], 0)
                    else:
                        self.assertGreater(d[0], 0)

    def test_saved_partial(self):
        a, b = self.info["routes"][0]["methods"]
        pairs = read(HERE / "partial-pair.json")
        self.assertTrue(pairs["control"]["all_endpoints_partial"])
        self.assertTrue(pairs["weighted_passed"])
        self.assertTrue(pairs["control"]["passed"])
        self.assertEqual(
            [
                y[-1][0] - x[-1][0]
                for x, y in zip(a["trials"], b["trials"], strict=True)
            ],
            [24, 5, -8],
        )
        for n in self.info["levels"]:
            self.assertEqual(
                pairs["matches"][str(n)],
                read(HERE / f"partial-pair-{n}.json")["matches"][str(n)],
            )

    def test_changed_reference(self):
        with patch("opening_matrix.sha", return_value="bad"):
            with self.assertRaisesRegex(ValueError, "native controls"):
                pair("partial", "x")
            with self.assertRaisesRegex(ValueError, "study input"):
                pair("original", "x")

    def test_invalid_direction(self):
        example = read(HERE / "partial-12.json")
        metric = example["fields"]["reaction"]["by_stage"]["recontact"]
        metric["cosine"] *= -1
        with self.assertRaisesRegex(ValueError, "trend"):
            verified(example)
        metric["fine_norm"] = float("nan")
        with self.assertRaisesRegex(ValueError, "norm"):
            checked_score(metric)

    def test_reject_order_when_both_zero(self):
        cell = read(HERE / "partial-12.json")["fields"]["pore"]["common"]
        cell["observed_order"] = 1.2
        with self.assertRaisesRegex(ValueError, "undefined"):
            checked_score(cell)
