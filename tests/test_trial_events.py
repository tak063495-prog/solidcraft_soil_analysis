"""Check the retry map independently of a generated trial directory."""

import math
import unittest

from scripts.trial_events import collect, progress_bin


def surface():
    points = []
    for face in (0, 1):
        for j in range(16):
            xy = [(j + 1) / 32, 0.75]
            points.append(
                {
                    "joint": "Seam",
                    "face": face,
                    "owners": [3, 7] if face == 0 else [4, 6],
                    "xyz": [*(xy if face == 0 else xy[::-1]), 0.5],
                    "weight": 1 / 32,
                }
            )
    return points


def fixture():
    stages = []
    for name, n, both, early in (
        ("initial_equilibrated", 0, 0, 0),
        ("shear", 33, 0, 0),
        ("open", 129, 84, 39),
        ("recontact", 87, 61, 0),
        ("reverse", 0, 0, 0),
        ("reload", 173, 107, 40),
        ("return", 85, 47, 0),
    ):
        rows = []
        # Consecutive rejected intervals halve until one is accepted.
        end = 1.0
        for j in range(n):
            if name == "reload" and j == 68:
                rows.append(
                    {
                        "from": 0,
                        "to": end,
                        "accepted": False,
                        "path": {"event": None, "over_budget": True, "retry": end / 2},
                    }
                )
                end /= 2
            path = {
                "event": [end * (0.75 if j < early else 0.5), j % 32],
                "retry": end / 2,
                "over_budget": j < both,
                "event_states": ["stick", "slip", "slip", "open"],
            }
            rows.append({"from": 0, "to": end, "accepted": False, "path": path})
            end /= 2
        rows.append(
            {
                "from": 0,
                "to": end,
                "accepted": True,
                "path": {"over_budget": False, "event": None},
            }
        )
        stages.append({"name": name, "attempts": rows})
    return {"id": "WetRefined", "stages": stages}


class RetryMap(unittest.TestCase):
    def test_exact_bins_on_representable_values(self):
        for x, i in [
            (0.5, 5),
            (math.nextafter(0.5, 0), 4),
            (0.3, 2),
            (math.nextafter(0.3, 1), 3),
            (math.nextafter(1, 0), 9),
        ]:
            self.assertEqual(progress_bin(x), i)
        for x in (0, 1, True, math.nan, math.inf, "1"):
            with self.assertRaises(ValueError):
                progress_bin(x)

    def test_event_order_and_retry_after_eventless_failure(self):
        data = collect(fixture(), surface())
        self.assertEqual(data["other"], [[5, 68]])
        self.assertEqual(len(data["events"]), 507)
        self.assertEqual(data["points"][31], [0.75, 0.5, 0.5, 1])
        self.assertEqual(
            data["events"][33],
            [2, 0, 0, 7, 0, 1, 0.75, 0.5, 1, "stick", "slip", "slip", "open"],
        )
        self.assertEqual(data["events"][33 + 129 + 87 + 68][:3], [5, 69, 4])

    def test_wrong_geometry_or_quadrature_index(self):
        points = surface()
        points[1]["xyz"] = points[0]["xyz"]
        with self.assertRaisesRegex(ValueError, "quadrature"):
            collect(fixture(), points)
        for i in (-1, 32, True, 1.0):
            data = fixture()
            data["stages"][1]["attempts"][0]["path"]["event"][1] = i
            with self.assertRaisesRegex(ValueError, "location"):
                collect(data, surface())

    def test_retry_targets_and_displayed_breakdown_checked(self):
        for key, value, reason in (
            ("retry", 0.4, "retry"),
            ("event", [0.25, 0], "location"),
            ("event", [0.7, 0], "counts"),
            ("over_budget", True, "counts"),
            ("event_states", ["bad"] * 4, "location"),
        ):
            sample = fixture()
            sample["stages"][1]["attempts"][0]["path"][key] = value
            with self.assertRaisesRegex(ValueError, reason):
                collect(sample, surface())

    def test_reject_changed_retry_without_event(self):
        data = fixture()
        data["stages"][5]["attempts"][69]["from"] = 0.01
        with self.assertRaisesRegex(ValueError, "retry"):
            collect(data, surface())
