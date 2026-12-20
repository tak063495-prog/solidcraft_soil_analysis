"""The signed endpoints share an immutable prefix, with one history bound per side."""

import json
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-convergence"))
sys.path.insert(0, str(HERE.parent / "2026-12-12-contact-trace"))
import direction_balance as db
from feedback_857 import PAIRS, records, verified
from slip_space import chain_to


class Contact(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.comparison = json.loads((HERE / "slip.json").read_bytes())
        cls.last = cls.comparison["last"]
        cls.chain, cls.head = chain_to(cls.last)

    def test_exact_corrections(self):
        import numpy as np
        from audit_contact import exact_ticks

        u = np.array([1.0, 3.0, -3.0, 0.0]) / (1 << 19)
        v = np.zeros_like(u)
        free = np.array([True, True, True, False])
        self.assertEqual(
            exact_ticks(u, v, free), [1907348632812, 5722045898438, -5722045898438]
        )
        v[-1] = 1e-18
        with self.assertRaises(ValueError):
            exact_ticks(u, v, free)
        with self.assertRaises(ValueError):
            exact_ticks(np.full(4, np.nan), v, free)

    def test_prefix(self):
        self.assertGreaterEqual(self.last, 860)
        self.assertEqual(self.comparison["chain"], self.head)
        self.assertEqual(self.head, getattr(db, f"FIXED_{self.last}_HASH"))
        for step in range(860, self.last + 1):
            data = self.chain[step]
            self.assertEqual(data["prior"], getattr(db, f"FIXED_{step - 1}_HASH"))
            self.assertEqual(data["direction"], db.direction_for(step))
            h = verified(json.loads(records(step)[0].read_bytes()), step)
            for side, row in data["sides"].items():
                self.assertTrue(row["fixed_correction"])
                self.assertEqual(len(row["correction"]), 600)
                self.assertLess(row["factor_ppb"], 10**9)
                self.assertLess(row["after"]["upper"], 10**8)
                self.assertEqual(row["transport"], h[side])
                self.assertEqual(
                    row["after"]["history_upper"], h[side]["history_upper"]
                )
        with (
            patch.dict(db.FIXED_FILES, {860: (db.FIXED_860, "0" * 64)}),
            self.assertRaises(ValueError),
        ):
            chain_to(self.last)

    def test_refinement(self):
        for side, r in self.chain[860]["sides"].items():
            self.assertGreaterEqual(r["pilot"]["upper"], 10**8)
            self.assertEqual(r["selection_coverage"], [19, 20])
            self.assertEqual(r["after"]["depth"], 14)
            self.assertEqual(r["after"]["visits"], 207477462)
            self.assertEqual(
                r["after"]["upper"], {"plus": 90319042, "minus": 90322932}[side]
            )

    def test_history(self):
        p, _, head, _, _ = records(861)
        self.assertEqual(head, db.FIXED_860_HASH)
        r = verified(json.loads(p.read_bytes()), 861)
        for side, v in r.items():
            self.assertEqual(
                v["history_upper"], {"plus": 68059998, "minus": 68064218}[side]
            )
            self.assertLess(v["history_upper"], v["sector_history_upper"])

    def test_861(self):
        for side, row in self.chain[861]["sides"].items():
            self.assertEqual(
                row["after"]["upper"], {"plus": 97135569, "minus": 97140537}[side]
            )
            self.assertEqual(row["after"]["visits"], 251662382)
            self.assertEqual(row["after"]["depth"], 14)
            self.assertEqual(row["after"]["last"], 19)

    def test_history_862(self):
        p, _, head, _, _ = records(862)
        self.assertEqual(head, self.head)
        pre = json.loads(p.read_bytes())
        for side, v in verified(pre, 862).items():
            self.assertGreater(v["sector_history_upper"], 10**8)
            self.assertEqual(
                v["history_upper"], {"plus": 81144102, "minus": 81148908}[side]
            )
            self.assertEqual(v["direction"]["rate_ppb"], 14363569)
            self.assertEqual(len(v["factors_ppb"]), 32)
            self.assertNotIn("after", v)
        with self.assertRaises(ValueError):
            verified({**pre, "prior": db.FIXED_860_HASH}, 862)
        with self.assertRaises(ValueError):
            chain_to(max(db.FIXED_FILES) + 1)
        with self.assertRaises(ValueError):
            db.certificate(862)
        with self.assertRaises(ValueError):
            records(max(PAIRS) + 1)

    def test_871_feedback_excludes_endpoint(self):
        path, _, prior, _, _ = records(871)
        self.assertEqual(prior, db.FIXED_870_HASH)
        for side, result in verified(json.loads(path.read_bytes()), 871).items():
            self.assertEqual(
                result["history_upper"], {"plus": 73902580, "minus": 73907188}[side]
            )
            self.assertNotIn("after", result)

    def test_slip_endpoints(self):
        for paths in self.comparison["sides"].values():
            self.assertEqual(set(paths), {"p8", "4", "5", "6"})
            for path in paths.values():
                self.assertEqual(path["source"]["chain"], self.head)
                self.assertEqual(
                    [r["step"] for r in path["endpoints"]],
                    list(range(858, self.last + 1)),
                )
                for row in path["endpoints"]:
                    for kind in ("field", "signed"):
                        self.assertEqual(row[kind]["status"], "below")
                        self.assertLess(row[kind]["upper_ppb"], 1000000)


if __name__ == "__main__":
    unittest.main()
