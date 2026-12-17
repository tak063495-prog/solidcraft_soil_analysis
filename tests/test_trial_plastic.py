import unittest

from scripts import trial_plastic as t


class PlasticTest(unittest.TestCase):
    def test_two_layers_yield_in_order_and_retain_history(self):
        lower, upper = [list(t.history(l, t.LOADS)) for l in t.LAYERS]
        self.assertEqual(lower[2][-1], "elastic")
        self.assertEqual(upper[2][-1], "compression_edge")
        for steps in (lower, upper):
            self.assertEqual(
                [s[-1] for s in steps[3:]],
                ["compression_edge"] * 2 + ["elastic"] * 3 + ["compression_edge"],
            )
            self.assertEqual(steps[4][2:5], steps[5][2:5])
            self.assertEqual(steps[4][:-1], steps[7][:-1])
            self.assertGreater(steps[8][3], steps[4][3])
        self.assertAlmostEqual(sum(lower[-1][2][:3]), -2.681701315206e-5, places=12)
        self.assertAlmostEqual(sum(upper[-1][2]), 0.0)

    def test_hand_calculation(self):
        # phi = psi = nu = 0 and c=1. Purely elastic up to q=2,
        # then sigma_h = q-2, eps_v=(q+2*(q-2))/E.
        a = list(t.history((1000.0, 0.0, 1.0, 0.0, 0.0), [0.0, 2.0, 4.0, 3.0]))
        self.assertEqual(a[1][0], 0.002)
        self.assertEqual(a[2][1][:3], [2.0, 2.0, 4.0])
        self.assertEqual(a[2][2][:3], [-0.002, -0.002, 0.004])
        self.assertEqual(a[2][0], 0.008)
        self.assertEqual(a[3][0], 0.007)
        self.assertEqual(a[3][4], 0.008)

    def test_unsupported_reversal_and_confined_only(self):
        with self.assertRaises(ValueError):
            t.response(t.LAYERS[0], 0, 6)
        with self.assertRaises(ValueError):
            t.response((10000.0, 0.42, 0.35, 30.0, 0.0), 2, 2)

    def test_half_steps_leave_permanent_strain_unchanged(self):
        for layer in t.LAYERS:
            base = list(t.history(layer, t.LOADS))
            refined = list(t.history(layer, t.CASES["halves"][1]))
            self.assertEqual([r[:4] for r in base], [r[:4] for r in refined[::2]])
            self.assertLess(refined[-1][4], base[-1][4])

    def test_checker_rejects_wrong_branch_and_hidden_drift(self):
        # Hand-calculated two-frame uniaxial fixture.
        layer = (1000.0, 0.0, 1.0, 0.0, 0.0)
        data = {
            "schema": "soil-fem-stage-result/4",
            "complete": True,
            "frames": [],
            "attempts": [
                {
                    "accepted": True,
                    "progress_from": 0,
                    "progress_to": 1,
                    "stage": "pressure_1",
                }
            ],
        }
        rows = []
        for i, q in enumerate([0, 4]):
            label = "pressure_1" if i else "initial_equilibrated"
            rows.append(
                {
                    "pressure_kpa": q,
                    "stage": label,
                    "index": i,
                    "max_change_from_first_mm": i * 8,
                    "max_total_mm": i * 8,
                    "min_z_mm": -i * 8,
                }
            )
            mat = {
                "last_return": "compression_edge" if i else "elastic",
                "effective_stress_compression_positive_kpa": [i * 2, i * 2, q, 0, 0, 0],
                "plastic_strain_compression_positive": [
                    -0.002 * i,
                    -0.002 * i,
                    0.004 * i,
                    0,
                    0,
                    0,
                ],
                "equivalent_plastic_strain": 0.004 * i,
                "plastic_work_kpa": 0.008 * i,
            }
            state = {
                "surface_pressure_kpa": q,
                "material_states": [mat.copy() for _ in range(12)],
                "displacement_m": [
                    [0.0, 0.0, -0.004 * i * (n // 4)] for n in range(12)
                ],
            }
            data["frames"].append(
                {
                    "state": state,
                    "name": label,
                    "relative_force_residual": 0,
                    "applied_force_kn": [0, 0, -10 - q],
                    "support_reaction_kn": [0, 0, 10 + q],
                    "force_balance_error_kn": [0] * 3,
                }
            )

        def check():
            t.check_result(data, rows, [layer, layer], [0, 4])

        check()
        for obj, key, val in [
            (state["material_states"][6], "last_return", "elastic"),
            (state["material_states"][1], "equivalent_plastic_strain", 0.003),
            (state["material_states"][0], "plastic_work_kpa", float("nan")),
            (data["attempts"][0], "progress_to", 0.5),
            (rows[1], "min_z_mm", 0),
        ]:
            old = obj[key]
            obj[key] = val
            with self.assertRaises(ValueError):
                check()
            obj[key] = old
