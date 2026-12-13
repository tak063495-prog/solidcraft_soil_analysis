"""Budget and continuity checks on standalone iteration traces."""

import unittest

from late_matrix_audit import read_samples


def trace(n, complete):
    rows = []
    for i in range(0, n + 1, 10):
        line = f"{i},{1 / (i + 1) if i < n else 1e-11 if complete else 2e-10}\n"
        rows.append(line)
        if i and i % 500 == 0 and (i < n or not complete):
            rows.append(line)
    return "".join(rows).encode()


class Samples(unittest.TestCase):
    def test_end_of_cycle(self):
        for n in (500, 1150, 1500, 3000):
            self.assertTrue(read_samples(trace(n, True), n, 1e-11, True)["complete"])

    def test_limit(self):
        info = read_samples(trace(3000, False), 3000, 2e-10, False)
        self.assertEqual(len(info["checkpoints"]), 7)
        self.assertFalse(info["complete"])

    def test_budget_and_gaps(self):
        raw = trace(3000, False)
        for changed in (
            raw[:-1],
            raw.replace(b"100,", b"101,", 1),
            raw.replace(b"500,", b"501,", 1),
            raw.replace(b"0,1.0", b"0,1e-12", 1),
            raw + b"3000,2e-10\n",
        ):
            with self.assertRaises(ValueError):
                read_samples(changed, 3000, 2e-10, False)
        with self.assertRaises(ValueError):
            read_samples(raw, 3000, 2e-10, True)
