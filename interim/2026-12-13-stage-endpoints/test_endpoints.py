"""Run via python -m unittest discover -s interim/2026-12-13-stage-endpoints."""

import copy
import math
import unittest

import verify


class ExactEndpoints(unittest.TestCase):
    def setUp(self):
        self.case = verify.prescribed("fixed")
        self.frames = [{}]
        for i, (s, b, p, h) in enumerate(
            zip(
                self.case["stages"],
                [-0.1, 0.04, 0.04, 0.04, 0.04],
                [0.0, 0.0, 20.0, 0.04, 0.04],
                [0.75, 0.75, 0.75, 0.75, 0.04],
                strict=True,
            ),
            1,
        ):
            self.frames.append(
                dict(
                    name=s["name"],
                    state=dict(
                        stage_index=i,
                        stage_progress=1.0,
                        boundary_factor=b,
                        surface_pressure_kpa=p,
                        hydrostatic_water_level_m=h,
                    ),
                )
            )

    def test_one_ulp_in_current_or_inherited_target(self):
        self.assertEqual(verify.targets(self.case, self.frames), [])
        for frame in self.frames[1:]:
            for key in (
                "boundary_factor",
                "surface_pressure_kpa",
                "hydrostatic_water_level_m",
                "stage_progress",
            ):
                with self.subTest(stage=frame["name"], key=key):
                    state = frame["state"]
                    saved = state[key]
                    state[key] = math.nextafter(saved, -math.inf)
                    self.assertEqual(
                        verify.targets(self.case, self.frames),
                        [
                            dict(
                                stage=frame["name"],
                                field=key,
                                requested=saved,
                                actual=state[key],
                            )
                        ],
                    )
                    state[key] = saved

    def test_missing_reordered_or_duplicated_frame(self):
        for frames in (
            self.frames[1:],
            [*self.frames[:2], *self.frames[3:], self.frames[2]],
            [*self.frames[:2], self.frames[1], *self.frames[3:]],
        ):
            with self.assertRaises(ValueError):
                verify.targets(self.case, frames)

    def test_only_last_decimal_step_can_move(self):
        old = []
        for stage in self.case["stages"]:
            t = 0.0
            for _ in range(10):
                old.append(
                    dict(
                        stage=stage["name"],
                        progress_from=t,
                        progress_to=t + 0.1,
                        accepted=True,
                        reason="converged",
                    )
                )
                t += 0.1
        new = copy.deepcopy(old)
        for a in new[9::10]:
            a["progress_to"] = 1.0
        self.assertEqual(verify.changes("decimal", old, new), [10, 20, 30, 40, 50])
        for i, field, value in (
            (4, "progress_to", 0.5000000000000001),
            (9, "progress_to", 0.9999999999999999),
            (39, "accepted", False),
            (17, "reason", "changed"),
        ):
            with self.subTest(trial=i, field=field):
                altered = copy.deepcopy(new)
                altered[i][field] = value
                with self.assertRaises(ValueError):
                    verify.changes("decimal", old, altered)

    def test_four_golden_histories(self):
        data = verify.load(verify.HERE / "comparison.json")
        cases = data["cases"]
        self.assertEqual(sum(x["audited_frames"] for x in cases.values()), 18)
        self.assertEqual(sum(x["attempts"] for x in cases.values()), 3235)
        self.assertEqual(sum(x["accepted"] for x in cases.values()), 2931)
        self.assertEqual(
            [len(cases[n]["legacy_mismatches"]) for n in verify.CASES], [7, 14, 1, 0]
        )
        for name, x in cases.items():
            self.assertEqual(
                x["legacy_stable_sha256"] == x["corrected_stable_sha256"],
                name == "opening",
            )
            self.assertLess(x["audit"]["maximum_relative_force_residual"], 1e-8)

    def test_comparison_includes_both_calculated_histories(self):
        ref = verify.load(verify.HERE / "comparison.json")
        data = copy.deepcopy(ref)
        data["cases"]["fixed"]["corrected_sha256"] = "0" * 64
        verify.regression(data, ref)
        for k in (
            "corrected_stable_sha256",
            "legacy_stable_sha256",
            "accepted",
            "audit",
        ):
            with self.subTest(key=k):
                altered = copy.deepcopy(data)
                altered["cases"]["fixed"][k] = None
                with self.assertRaises(ValueError):
                    verify.regression(altered, ref)
        del data["cases"]["decimal"]
        with self.assertRaises(ValueError):
            verify.regression(data, ref)
