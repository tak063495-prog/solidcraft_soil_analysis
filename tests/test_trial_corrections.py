import unittest

from scripts import trial_corrections as c


class Corrections(unittest.TestCase):
    def test_historical_prefix_and_hash(self):
        self.assertEqual(
            c.audit(
                "f8444c49586513c0052b6c98f29aebe99941bd1fbe322555b6ec94521cdad892",
                end=870,
            ),
            15600,
        )
        with self.assertRaisesRegex(ValueError, "terminal"):
            c.audit("0" * 64, end=858)

    def test_only_publish_a_complete_verified_history(self):
        evidence = []
        with self.assertRaisesRegex(ValueError, "terminal"):
            c.audit("0" * 64, end=858, history=evidence)
        self.assertEqual(evidence, [])
        count = c.audit(
            "33f7ef49ac65d81ce928150395610fc9ea026248581e25571a01027bec2a9635",
            end=875,
            history=evidence,
        )
        self.assertEqual(count, 21600)
        self.assertEqual(
            [(v["step"], v["side"]) for v in evidence],
            [(k, s) for k in range(858, 876) for s in ("plus", "minus")],
        )
        for v in evidence:
            self.assertEqual(v["local"] + v["history"], v["total"])
            self.assertLess(v["total"], 10**8)

    def test_reject_constraint_drift_and_bad_tick(self):
        a = [0.0] * 750
        b = a.copy()
        mask = [1] * 600 + [0] * 150
        record = {"correction": [0] * 600, "change_upper": 0}
        self.assertEqual(c.check_vector(a, b, mask, record, 0.0), 600)
        b[602] = 1e-20
        with self.assertRaisesRegex(ValueError, "constraint"):
            c.check_vector(a, b, mask, record, 0.0)
        b[602] = 0.0
        record["correction"][400] = 1
        with self.assertRaisesRegex(ValueError, "different correction"):
            c.check_vector(a, b, mask, record, 0.0)
        record["correction"][400] = False
        with self.assertRaisesRegex(ValueError, "integer"):
            c.check_vector(a, b, mask, record, 0.0)

    def test_bounds_use_represented_motion(self):
        a = [0.0] * 750
        b = a.copy()
        mask = [1] * 600 + [0] * 150
        b[0] = 1.0e-18
        record = {"correction": [1] + [0] * 599, "change_upper": 2}
        self.assertEqual(c.check_vector(a, b, mask, record, 0.0), 600)
        record["change_upper"] = 1
        with self.assertRaisesRegex(ValueError, "bound"):
            c.check_vector(a, b, mask, record, 0.0)
