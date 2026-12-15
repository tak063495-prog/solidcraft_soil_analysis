"""Protect the offline mapping from certificate order to each nodal slice."""

import unittest

import numpy as np
from chain_view import (
    EXTENDED,
    LATEST,
    OUT,
    RANGE,
    REFINED,
    RESUMED,
    geometry,
    load,
    output,
    payload,
    render,
)
from direction_balance import REFINED_841


class ChainView(unittest.TestCase):
    def test_resumed_uses_only_checked_corrections(self):
        raw = RESUMED.read_bytes()
        self.assertEqual(raw, render(LATEST))
        self.assertNotIn(b"__SHOW_CLOSEUP__", raw)
        self.assertNotIn(b"__CLOSEUP__", raw)
        data = payload(LATEST)
        self.assertEqual(data["steps"][:22], payload(EXTENDED)["steps"])
        self.assertEqual(len(data["steps"]), 28)
        for row in data["steps"][22:]:
            side = row["side"]
            step = row["step"]
            if step == 841:
                trial = load(output(step))["sides"][side]["after"]
                self.assertEqual(
                    data["initial"][side], [trial["lower"], trial["upper"]]
                )
                source = REFINED_841
            else:
                source = output(step)
            final = load(source)["sides"][side]
            self.assertEqual(row["after"][1], final["after"]["upper"])
            self.assertEqual(
                np.array(row["ticks"])[np.argsort(data["nodes"])].ravel().tolist(),
                final["correction"],
            )

    def test_html(self):
        self.assertEqual(OUT.read_bytes(), render())
        self.assertNotIn(b"__CERTIFIED__", OUT.read_bytes())

    def test_full_html(self):
        self.assertEqual(RANGE.read_bytes(), render(EXTENDED))
        for marker in (
            b"__LAST__",
            b"__LINE__",
            b"__FULL__",
            b"__PAIRS__",
            b"__COUNT__",
            b"__HALF__",
            b"__CERTIFIED__",
            b"__UNKNOWN__",
        ):
            self.assertNotIn(marker, RANGE.read_bytes())

    def test_coordinates_and_csv_order(self):
        data = payload(EXTENDED)
        self.assertEqual(data["steps"][:10], payload()["steps"])
        g = geometry()
        ids = data["nodes"]
        free = np.flatnonzero(np.isnan(g.constraint[::3]))
        self.assertEqual(sorted(ids), free.tolist())
        for i, node in enumerate(ids):
            x = i % 5 / 4
            y = 1 - (i % 25 // 5) / 4
            z = (i // 25 + int(i < 100)) / 8
            self.assertEqual(g.nodes[node].tolist(), [x, y, z])
            self.assertEqual(i < 100, node < 125)
        self.assertEqual(len(data["steps"]), 22)
        for item in data["steps"]:
            step = item["step"]
            cert = load(REFINED if step == 830 else output(step))
            row = cert["sides"][item["side"]]
            values = np.array(item["ticks"])[np.argsort(ids)]
            self.assertEqual(values.ravel().tolist(), row["correction"])
            self.assertTrue(
                0 <= item["after"][0] <= item["after"][1] < 10**8 < item["saved"][0]
            )
            self.assertLessEqual(max(item["before"][1], item["saved"][1]), 50 * 10**8)
