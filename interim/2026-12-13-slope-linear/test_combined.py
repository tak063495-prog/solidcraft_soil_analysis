import unittest

from combined import ORIGINS, PROBE, TRIAL, manifest, references, replay
from combined_audit import live


class Combined(unittest.TestCase):
    def test_reference_intervals(self):
        for label, counts in {"passage": (121, 60009), "middle": (97, 56467)}.items():
            with self.subTest(label=label):
                _, c = live(label)
                self.assertEqual(
                    (c["corrections"], c["completed_gmres_iterations"]), counts
                )
                self.assertEqual(c["progress"], ORIGINS[label][1] + 8 / 1024)
                self.assertEqual((len(c["attempts"]), c["accepted"]), (8, 8))
        self.assertEqual(manifest()[TRIAL], replay.sha(PROBE))
        with self.assertRaises(ValueError):
            references("late")
