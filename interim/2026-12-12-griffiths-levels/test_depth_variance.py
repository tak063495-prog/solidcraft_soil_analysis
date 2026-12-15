"""Check depth moments against analytic fields and direct Gauss integration."""

import unittest

import numpy as np
from depth_variance import OUTPUT, build, integrate, interval, layout
from fine_envelope import EDGES, geometry, nets, read, setup


def quadrature(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return list(zip((1 + x) / 2, w / 2, strict=True))


def direct(samples, slots):
    """Independent Tet10 Lagrange basis at a Duffy triangle x interval rule."""
    total = np.zeros(2)
    bias = np.zeros(2)
    scatter = np.zeros(2)
    for u, wu in quadrature(4):
        for v, wv in quadrature(4):
            lam = (1 - u, u * (1 - v), u * v)
            area = 2 * u * wu * wv
            values = []
            weights = []
            for slab in samples:
                for block, ids in zip(slab, slots, strict=True):
                    size = sum(w for w, (i, j) in zip(lam, ids, strict=True) if i != j)
                    for t, wt in quadrature(3):
                        q = np.zeros(4)
                        for w, (i, j) in zip(lam, ids, strict=True):
                            q[i] += w * (1 - t)
                            q[j] += w * t
                        shape = [z * (2 * z - 1) for z in q] + [
                            4 * q[i] * q[j] for i, j in EDGES
                        ]
                        values.append(np.array(shape) @ block)
                        weights.append(size * wt / len(samples))
            w = np.array(weights)
            fields = np.stack(values)
            mean = w @ fields
            total += area * (w @ (fields**2))
            bias += area * mean**2
            scatter += area * (w @ ((fields - mean) ** 2))
    return total, bias, scatter


class DepthVariance(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _, _, cls.cells, cls.links, *_ = setup()
        front = geometry()[0]
        cls.axis, cls.weights = layout(front, cls.cells, cls.links)
        cls.xyz = np.rint(np.array(front["nodes"]) * 80).astype(np.int64)

    def test_exact_quadratic(self):
        # t is physical depth in the whole model divided by the total width.
        # u_x=t^2, u_z=t + an arbitrary affine shift on the triangle.
        x, y, z = self.xyz.T
        for slabs in ((2 * y,), (y, 80 - y)):
            controls = []
            for t in slabs:
                field = np.stack((t * t, 80 * (t + 3 * x - 2 * z)), axis=-1).astype(
                    object
                )
                controls.append(nets(field, self.cells, self.links))
            total, mean, scatter, d = integrate(
                np.stack(controls, axis=1), self.axis, 6400
            )
            self.assertTrue(np.all(total[:, 0] * 5 == d))
            self.assertTrue(np.all(mean[:, 0] * 9 == d))
            self.assertTrue(np.all(scatter[:, 0] * 45 == 4 * d))
            self.assertTrue(np.all(scatter[:, 1] * 12 == d))
            np.testing.assert_array_equal(total, mean + scatter)

    def test_no_depth_component(self):
        x, _, z = self.xyz.T
        field = np.stack((x * x + x * z, z * z), axis=-1).astype(object)
        a = nets(field, self.cells, self.links)
        total, mean, scatter, _ = integrate(np.stack([a, a], axis=1), self.axis, 6400)
        np.testing.assert_array_equal(total, mean)
        self.assertFalse(scatter.any())

    def test_local_against_gauss(self):
        rng = np.random.default_rng(119)
        for j in (0, 122, 158, 315, 1599):
            s = slice(3 * j, 3 * j + 3)
            cells = self.cells[s]
            links = self.links[s]
            for layers in (1, 2):
                # Include arbitrary, differently signed polynomials on both slabs.
                fields = rng.integers(-12, 13, (layers, len(self.xyz), 2))
                controls = np.stack(
                    [nets(v.astype(object), cells, links) for v in fields], axis=1
                )
                t, b, v, d = integrate(controls, self.axis[j : j + 1], 1)
                truth = direct(fields[:, cells], links)
                np.testing.assert_allclose(
                    np.array([t[0], b[0], v[0]], float) / d,
                    truth,
                    rtol=2e-13,
                    atol=1e-13,
                )

    def test_exact_rounding(self):
        self.assertEqual(interval(0, 7), [0, 0])
        self.assertEqual(interval(4, 10**24), [2, 2])
        self.assertEqual(interval(4 * 10**30 + 1, 10**54), [2, 3])
        self.assertEqual(interval(4 * 10**30 - 1, 10**54), [1, 2])

    def test_held_record(self):
        record = read(OUTPUT)
        self.assertEqual(build(), record)
        self.assertEqual(
            record["one_to_full"], {"increased": 50, "equal": 0, "decreased": 1550}
        )
        for case, high in (("one", 3622220), ("reflected", 1501044), ("full", 1500665)):
            row = record[case]
            self.assertEqual(row["scatter_pm"]["xz"], [high - 1, high])
            self.assertEqual(row["largest_local_prism"], 159)
            self.assertEqual(len(row["local_rms_ceil_pm"]), 1600)
            self.assertEqual(
                max(row["local_rms_ceil_pm"]), row["largest_local_rms_pm"][1]
            )
