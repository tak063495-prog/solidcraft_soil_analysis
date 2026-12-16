import unittest

import contact


class Absolute(unittest.TestCase):
    def test_rounded_outward(self):
        for cell_count in [1, 2, 2**21, 2**42]:
            for a, b in ((0, 1), (1, 17), (10**10, 10**16)):
                ppb, absolute, ref = contact.bound(a, b, cell_count)
                den = cell_count * contact.U**2
                self.assertLessEqual(a * 10**18, ppb**2 * b)
                self.assertLessEqual(a * contact.FM**2, absolute**2 * den)
                self.assertLessEqual(ref**2 * den, b * contact.FM**2)
                self.assertGreater((ref + 1) ** 2 * den, b * contact.FM**2)
                if a:
                    self.assertGreater(a * contact.FM**2, (absolute - 1) ** 2 * den)
                    self.assertGreater(a * 10**18, (ppb - 1) ** 2 * b)

    def test_relative_and_absolute_limits(self):
        r, a, m = contact.REL, contact.LIMIT, contact.SMALL
        self.assertTrue(contact.verdict([r, a, m - 1]))
        self.assertFalse(contact.verdict([r + 1, a, m - 1]))
        self.assertFalse(contact.verdict([r, a + 1, m - 1]))
        self.assertTrue(contact.verdict([r, a + 1, m]))
        self.assertFalse(contact.verdict([r + 1, a, m]))
        with self.assertRaises(ValueError):
            contact.bound(0, 0, 2)

    def test_sticking_is_checked_before_skipping(self):
        fake = [(0, 0, 0, 0)] * 829 + [(1, 1, 1, 1)] * 3327
        fake[828] = (1, 1, 1, 1)
        with self.assertRaisesRegex(ValueError, "sticking"):
            contact.collect("plus", "d5", fake, 2)
