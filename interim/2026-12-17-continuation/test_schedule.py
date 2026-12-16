"""Check the transpose sweep, constrained direction, and full-history Newton step."""

import contextlib
import io
import unittest
from types import SimpleNamespace

import numpy as np
from adjoint import compute
from scipy.optimize import brentq
from scipy.sparse import csc_matrix
from sensitivity import F, Probe, gradients, plane
from steer import controls, system
from window import correction


def model():
    m = SimpleNamespace(
        B=csc_matrix([[1.0], [0.0], [0.3], [0.1], [0.7], [-0.1]]),
        w=np.ones((2, 1)),
        load=np.array([200.0]),
    )
    m.BT = m.B.T
    m.stiffness = lambda D: Probe.stiffness(m, D)
    return m


def path(m, q):
    u = []
    s = np.zeros((2, 4))
    for p in q:

        def trial(dx, prior=s, load=p):
            a = prior + (m.B @ np.array([dx])).reshape(-1, 3) @ plane.CE.T
            new = plane.return_map(a, F, tangent=False)[0]
            return new, (m.BT @ new[:, :3].reshape(-1))[0] - load * m.load[0]

        d = brentq(lambda v: trial(v)[1], 0.0, 0.01, xtol=1.0e-16)
        s = trial(d)[0]
        u.append(d + (u[-1] if u else 0.0))
    return np.array(u)[:, None]


class History(unittest.TestCase):
    def test_transpose(self):
        m = model()
        q = np.array([0.32, 0.6, 0.79])
        u = path(m, q)
        base = SimpleNamespace(hist=[np.zeros(1)], stress=np.zeros((2, 4)))
        for site in range(2):
            with contextlib.redirect_stdout(io.StringIO()):
                _, values = gradients(m, base, q, u, site)
            np.testing.assert_allclose(compute(m, u, site), values[-1][1], atol=3.0e-5)

    def test_control_metric(self):
        rng = np.random.default_rng(869)
        n = 9
        K = system(
            rng.normal(size=(n, 4, n)),
            np.arange(n) + 1.0,
            rng.normal(size=(n + 1, 4)),
            0.0,
            0.3,
        )
        g = rng.normal(size=n)
        w = controls(K, g)
        self.assertAlmostEqual(g @ w, 0.0)
        self.assertEqual(w[-1], 1.0)
        for _ in range(40):
            v = rng.normal(size=n)
            v[-1] = 0.0
            v[0] -= (v @ g) / g[0]
            self.assertLess(w @ K @ w, (w + v) @ K @ (w + v))

    def test_window_direction(self):
        m = model()
        q = np.array([0.32, 0.6, 0.79])
        u = path(m, q)
        dv = np.diff(u, axis=0, prepend=np.zeros((1, 1)))
        d, dp = correction(m, np.zeros((2, 4)), dv, q, 0.0, 0.790001, 0.1, False)
        self.assertAlmostEqual(dp[-1], 0.000001)
        np.testing.assert_allclose(
            np.cumsum(dv + d, axis=0), path(m, q + dp), atol=1.0e-12, rtol=1e-10
        )
