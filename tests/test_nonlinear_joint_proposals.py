"""Check a real nonlinear rejection and the subsequent reassembled equilibria."""
import importlib.util
from pathlib import Path
import tempfile
import unittest
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from joint_slip_forecast import ClosedSlipForecast
sys.path.pop(0)

HERE = Path(__file__).resolve().parents[1] / 'interim/2026-11-22-impl-c01-c03-nonlinear'
spec = importlib.util.spec_from_file_location('nonlinear_c03_probe', HERE/'probe_c03.py')
study = importlib.util.module_from_spec(spec)
spec.loader.exec_module(study)


class NonlinearJointProposals(unittest.TestCase):
    def test_failed_open_increment_reaches_same_anchor_with_unchanged_force_gate(self):
        old = study.measure(False, False)
        new = study.measure(False, True)
        self.assertIn('independent line search', old['stop'])
        self.assertEqual(old['rejected'][0], new['rejected'][0])
        self.assertEqual(old['prefix_sha256'], new['prefix_sha256'])
        self.assertEqual(new['stop'], 'observation point')
        self.assertEqual(new['last']['progress'], old['rejected'][0]['target'])
        self.assertGreater(len(new['observed_phase']), 1)
        self.assertLess(new['maximum_reassembled_force'], 1e-10)
        self.assertFalse(new['numerical_acceptance'])

    def test_mc_edge_rechecks_the_existing_principal_order_gate(self):
        import numpy as np
        import c03diag_mc as mc
        mat = study.read(HERE.parents[1] / 'examples/ground-joint-water-mc.json')['materials'][0]['mohr_coulomb']
        mat['cohesion_kpa'] = 30.
        # Strain from an admissible edge stress to a trial just outside both shear faces.
        bottom = (.5*82 - 2*30*np.cos(np.deg2rad(30))) / 1.5
        old = dict(effective_stress_compression_positive_kpa=[82., 82., bottom, 0., 0., 0.],
                   plastic_strain_compression_positive=[0.]*6, void_ratio=.7,
                   equivalent_plastic_strain=0., plastic_work_kpa=0.)
        nu = mat['poisson']
        compliance = (np.eye(3)*(1+nu) - nu) / mat['young_kpa']
        strain = np.r_[compliance @ [5e-6, 4.95e-6, -5e-6], [0.]*3]
        with self.assertRaisesRegex(ArithmeticError, 'inadmissible principal order'):
            mc.step(mat, old, strain)
        result = mc.step(mat, old, strain, require_order=True)
        stress = result['effective_stress_compression_positive_kpa']
        self.assertGreaterEqual(stress[0], stress[1] - 1e-8*(82+5e-6))
        self.assertLess(mc.normalized_yield(mat, stress), 1e-8)
        self.assertEqual(old['plastic_strain_compression_positive'], [0.]*6)

    def test_independent_proposals_resolve_all_anchors_and_check_both_half_steps(self):
        path = HERE.parent / '2026-12-12-c01-switch-event-localization/study.py'
        spec = importlib.util.spec_from_file_location('nonlinear_c01_study', path)
        c01 = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(c01)
        examples = HERE.parents[1] / 'examples'
        mesh = c01.read(examples / 'joint-water-column-tet10-mesh.json')
        ground = c01.fem.normalize_ground(c01.read(examples / 'ground-joint-water-mc.json'))
        stages = c01.fem.normalize_stage_case(c01.read(examples / 'stages-joint-water-cycle.json'))
        steps = 8
        case = c01.prior.configuration(stages, steps, 5e-5)
        case['settings']['minimum_increment'] = min(case['settings']['minimum_increment'], 1/(steps*65536))
        control = c01.path_settings(True)
        case['joint_system']['global_step_control'] = dict(path_error=control)
        result = c01.reference._reference(mesh, ground, case, steps, 1, 7, False, True,
                                          maximum_m=5e-5, path_error=control)
        anchors = {(phase, i/steps) for phase in c01.STAGES for i in range(1, steps+1)}
        self.assertLessEqual(anchors, {(row['stage'], row['progress']) for row in result['path']})
        self.assertTrue(all(min(row['contact_partition_counts']) >= 4 for row in result['path']))
        self.assertTrue(any(not trial['accepted'] for trial in result['attempts']))
        for trial in result['attempts']:
            audit = trial['joint_path_error']
            self.assertGreater(audit['proposed_increment'], 0.)
            self.assertLess(max(trial['relative_force_residual'], audit['midpoint_relative_force_residual'],
                                audit['fine_relative_force_residual']), 1e-10)
            inside = (audit['maximum_slip_error_m'] <= audit['slip_budget_m']
                      and audit['maximum_dissipation_error_kpa_m'] <= audit['dissipation_budget_kpa_m'])
            self.assertEqual(trial['accepted'], inside)

    def test_documents_keep_unachieved_decision_under_windows_line_endings(self):
        for name in ('README.ja.md', 'REPRODUCE.ja.md'):
            original = (HERE/name).read_text(encoding='utf-8')
            for ending in ('\n', '\r\n'):
                with self.subTest(name=name, ending=repr(ending)), tempfile.TemporaryDirectory() as tmp:
                    path = Path(tmp)/name
                    path.write_bytes(original.replace('\n', ending).encode())
                    self.assertTrue(path.read_text(encoding='utf-8').endswith('C-01・C-03 は未達、passed=false。\n'))


class ClosedContactPrediction(unittest.TestCase):
    def model(self, rotation=None, **kwargs):
        r = np.eye(3) if rotation is None else rotation
        # One 3D node tied to a prescribed support by springs.
        data = dict(K=np.kron([[1., -1.], [-1., 1.]], 500. * np.eye(3)),
                    P=np.eye(6)[:3], C=np.eye(6)[None, :3],
                    w=[2.], lift=np.r_[np.zeros(3), r @ [0.001, 0.003, -0.0002]],
                    normals=[r[:, 2]], kn=[1000.], kt=[200.], mu=[0.3],
                    parts=8, max_increment=0.01)
        return ClosedSlipForecast(**{**data, **kwargs})

    def test_sticking_matches_direct_spring_equilibrium_from_wrong_initial_guess(self):
        model = self.model()
        q = np.array([[0., 0., -10.]])
        guess = np.zeros((1, 3))
        result = model.predict(q, guess, 1.)
        expected = model.imposed * 500. / np.array([900., 900., 2500.])
        np.testing.assert_allclose(result.coarse.jump, expected, atol=1e-17)
        np.testing.assert_allclose(result.middle.jump + result.fine.jump, expected, atol=1e-17)
        np.testing.assert_array_equal(result.error, 0.)
        np.testing.assert_array_equal(guess, 0.)
        np.testing.assert_array_equal(q, [[0., 0., -10.]])

    def test_sliding_tangent_includes_rotating_direction_and_normal_capacity(self):
        model = self.model()
        q = np.array([[3., 0., -10.]])
        delta = np.array([[0.001, 0.003, 0.0002]])
        result = model.path(q, delta)
        self.assertGreater(np.linalg.norm(result.plastic), 0.)
        self.assertAlmostEqual(np.linalg.norm(result.traction[0, :2]), 0.3 * 9.8)
        for column in range(3):
            step = np.eye(3)[column:column+1] * 1e-8
            diff = model.path(q, delta + step).traction - model.path(q, delta - step).traction
            np.testing.assert_allclose(result.tangent[:, :, column], diff / 2e-8,
                                       rtol=1e-7, atol=1e-7)

    def test_rotated_friction_prediction_and_slip_error(self):
        q = np.array([[3., 0., -10.]])
        delta = np.array([[0.001, 0.003, 0.0002]])
        r = np.array([[1., -2., 2.], [2., 2., 1.], [-2., 1., 2.]]) / 3.
        a = self.model().predict(q, delta, 1.)
        b = self.model(r).predict(q @ r.T, delta @ r.T, 1.)
        self.assertGreater(np.linalg.norm(a.error), 1e-10)
        np.testing.assert_allclose(a.error @ r.T, b.error, atol=5e-16, rtol=1e-10)
        np.testing.assert_allclose(a.fine.traction @ r.T, b.fine.traction, atol=1e-12)

    def test_unsupported_partition_and_open_contact_are_refused(self):
        for invalid in (0, True, 50001):
            with self.subTest(parts=invalid), self.assertRaises(ValueError):
                self.model(parts=invalid)
        model = self.model()
        for q, delta in (([0., 0., 0.], [0., 0., -0.01]),
                         ([0., 0., -10.], [0., 0., 0.01]),
                         ([0., 0., -10.], [0.081, 0., 0.]),
                         ([4., 0., -10.], [0., 0., 0.]),
                         ([0., 0., -10.], [np.nan, 0., 0.])):
            with self.subTest(q=q, delta=delta), self.assertRaises(ValueError):
                model.path([q], [delta])

    def test_prescribed_sliding_work_and_switch_guard(self):
        model = self.model(C=np.eye(6)[None, 3:], lift=[0., 0., 0., .025, 0., 0.])
        q = np.array([[1., 0., -10.]])
        rate = model.rate(q, [False])
        result = model.predict(q, rate, 1.)
        np.testing.assert_allclose(result.coarse.plastic, [[.015, 0., 0.]], atol=1e-16)
        np.testing.assert_allclose(result.coarse.dissipation, [.045], atol=1e-16)
        np.testing.assert_allclose(result.work_error, 0., atol=1e-16)
        when, point = model.first_event(q, [False], result, 1., 1/64)
        self.assertAlmostEqual(when, .4)
        self.assertEqual(point, 0)
        self.assertIsNone(model.first_event(q, [False], result, 1., .41))

    def test_tangent_selects_unloading_and_rejects_inconsistent_sliding_state(self):
        model = self.model(lift=[0., 0., 0., -.001, 0., 0.])
        q = np.array([[3., 0., -10.]])
        rate = model.rate(q, [True])
        np.testing.assert_allclose(rate, [[-0.5 / 900., 0., 0.]], atol=1e-16)
        result = model.predict(q, rate, 1.)
        self.assertIsNone(model.first_event(q, [True], result, 1., 1/64))
        with self.assertRaises(ValueError):
            model.rate([[1., 0., -10.]], [True])
        with self.assertRaises(ValueError):
            model.rate(q, [1])
