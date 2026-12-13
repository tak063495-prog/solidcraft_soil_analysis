import copy
import unittest

from secant import ORIGINS, PROBE, TRIAL, manifest, references, replay
from secant_audit import check_seeds, live


def attempt(start, goal, previous, accepted):
    return [
        {"kind": "attempt_started", "progress": goal},
        {
            "kind": "predictor",
            "goal": goal,
            "start": start,
            "previous": previous,
            "enabled": previous is not None,
        },
        {"kind": "accepted" if accepted else "rejected", "progress": goal},
    ]


class SecantPredictor(unittest.TestCase):
    def test_control_intervals(self):
        for key, counts in zip(ORIGINS, [(71, 36756), (83, 55316)], strict=True):
            with self.subTest(path=key):
                _, stats = live(key)
                self.assertEqual(stats["accepted"], 8)
                self.assertEqual(stats["corrections"], counts[0])
                self.assertEqual(stats["completed_gmres_iterations"], counts[1])
                self.assertEqual(stats["progress"], ORIGINS[key][1] + 8 / 1024)
        self.assertEqual(manifest()[TRIAL], replay.sha(PROBE))
        with self.assertRaises(ValueError):
            references("other")

    def test_retry_uses_the_last_two_accepted_states(self):
        step = 1 / 1024
        rows = (
            attempt(0.0, step, None, True)
            + attempt(step, 2 * step, 0.0, False)
            + attempt(step, 1.5 * step, 0.0, True)
            + attempt(1.5 * step, 2 * step, step, True)
        )
        result, count = check_seeds(rows, 0.0)
        self.assertEqual(len(result), 8)
        self.assertEqual(count, 3)
        for index, key, changed in [
            (1, "enabled", True),
            (7, "previous", 2 * step),
            (7, "start", 2 * step),
            (10, "goal", 2.5 * step),
            (6, "progress", 2 * step),
        ]:
            bad = copy.deepcopy(rows)
            bad[index][key] = changed
            with self.assertRaises(ValueError):
                check_seeds(bad, 0.0)

    def test_skip_duplicate_or_unfinished(self):
        a, b, c = attempt(0.0, 1 / 1024, None, True)
        for rows in ([a, c], [a, b, b, c], [a, b], [a, a, b, c]):
            with self.assertRaises(ValueError):
                check_seeds(rows, 0.0)
