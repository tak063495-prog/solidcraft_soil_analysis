"""Regression checks for the independent Windows column acceptance test."""

import copy
import unittest

from scripts import trial_elastic as t


def history():
    layers = t.CASES["two_layers"]
    frames, csv = [], []
    for i, q in enumerate(t.PRESSURES):
        name = str(i)
        base = t.settlement(layers, 0.5, q)
        top = t.settlement(layers, 1, q)
        states = []
        for h in [q / 9, 6 * q / 19]:
            for _ in range(6):
                states.append(
                    {
                        "last_return": "elastic",
                        "equivalent_plastic_strain": 0,
                        "plastic_work_kpa": 0,
                        "effective_stress_compression_positive_kpa": [h, h, q, 0, 0, 0],
                    }
                )
        frames.append(
            {
                "state": {
                    "surface_pressure_kpa": q,
                    "displacement_m": [
                        [0, 0, -v] for v in (0, base, top) for _ in range(4)
                    ],
                    "material_states": states,
                },
                "name": name,
                "relative_force_residual": 0,
                "support_reaction_kn": [0, 0, 19 + q],
                "applied_force_kn": [0, 0, -19 - q],
                "force_balance_error_kn": [0, 0, 0],
            }
        )
        csv.append(
            {
                "stage": name,
                "index": i,
                "pressure_kpa": q,
                "max_change_from_first_mm": 1000 * top,
            }
        )
    return (
        {"complete": True, "schema": "soil-fem-stage-result/4", "frames": frames},
        csv,
        layers,
    )


class ElasticAcceptance(unittest.TestCase):
    def test_two_layer_order(self):
        low, high = t.CASES["two_layers"]
        # 1/M=(1+nu)(1-2nu)/((1-nu)E)
        self.assertAlmostEqual(t.settlement((low, high), 0.5, 5), 11 / 45000)
        self.assertAlmostEqual(t.settlement((high, low), 1, 5), 0.00035049707602339186)
        self.assertNotEqual(
            t.settlement((high, low), 0.5, 5), t.settlement((low, high), 0.5, 5)
        )
        t.check_result(*history())

    def test_interior_and_unloading(self):
        result, rows, layers = history()
        for key in [
            "stress",
            "yield",
            "reaction",
            "unload",
            "csv",
            "incomplete",
            "nan",
        ]:
            r, c = copy.deepcopy((result, rows))
            f = r["frames"][2]
            mat = f["state"]["material_states"][4]
            if key == "stress":
                mat["effective_stress_compression_positive_kpa"][3] = 0.002
            if key == "yield":
                mat["last_return"] = "compression_edge"
            if key == "reaction":
                f["support_reaction_kn"][2] += 1
            if key == "unload":
                r["frames"][-1]["state"]["displacement_m"][6][2] = 1e-7
            if key == "csv":
                c[1]["max_change_from_first_mm"] *= 0.001
            if key == "incomplete":
                r["complete"] = False
            if key == "nan":
                f["relative_force_residual"] = float("nan")
            with self.subTest(key=key), self.assertRaises(ValueError):
                t.check_result(r, c, layers)
