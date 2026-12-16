import os
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import contact
import numpy as np
from advance import Continuation
from compare_cell import face_peak
from graded import mesh
from pressure_check import bound
from rotation import check, generate
from slope_audit import audit

# isort: split
import peak
from cell_grid import ref


class Refinements(unittest.TestCase):
    def test_cell(self):
        for name, n in (
            ("reference", 6144),
            ("balanced", 2592),
            *((n, 1536) for n in ("edge", "mild", "tight", "base", "corner", "align")),
        ):
            m, _, case = mesh(name)
            cells = ref.cells(m)
            x = np.asarray(m["nodes"])
            self.assertEqual(len(cells), n)
            z = x[cells[:, :4]]
            vol = np.linalg.det(z[:, 1:] - z[:, :1]) / 6
            self.assertGreater(vol.min(), 0)
            self.assertAlmostEqual(vol.sum(), 1.0)
            self.assertLessEqual(
                3 * (len(x) - len(m["node_sets"]["bottom"])),
                case["settings"]["maximum_free_dofs"],
            )

    def test_sign_from_factorization(self):
        from probe import determinant_sign
        from scipy.sparse import csc_matrix
        from scipy.sparse.linalg import splu

        rng = np.random.default_rng(3591)
        for n in range(2, 12):
            mat = rng.standard_normal((n, n))
            for a in (mat, mat[::-1]):
                lu = splu(csc_matrix(a))
                self.assertEqual(np.linalg.slogdet(a)[0], determinant_sign(lu))

    def test_integer_padding(self):
        self.assertEqual(bound(0.0, 4, 1, [3.0, 4.0]), 1)
        self.assertEqual(bound(0.0, 4, 2, [3.0, 4.0]), 2)
        self.assertEqual(bound(0.0, 10**8, 0, [0.0, 0.0]), 10**8)
        with self.assertRaises(ValueError):
            bound(1e-10, 0, 0, [10.0])
        with self.assertRaises(ValueError):
            bound(0.0, -1, 0, [10.0])

    def test_invalid_strength_transition(self):
        # Strength must remain fixed until full gravity has been reached.
        m = Continuation(1, 2)
        with TemporaryDirectory() as root:
            path = Path(root) / "bad.npz"
            np.savez(
                path,
                coords=m.coords,
                cells=m.cells,
                free=m.free,
                ids=m.ids,
                load=m.load,
                u=np.zeros((1, len(m.load))),
                stress=np.zeros((len(m.w), 4)),
                progress=np.array([[0.25, 0.0, 0.0, 0.0, 0.0, 1.15]]),
            )
            with self.assertRaisesRegex(ValueError, "unexpected phase"):
                audit(path, None)

    def test_projection_moments(self):
        from plane import quadrature

        for mode in (2, 5, "midpoints"):
            points, weights = quadrature(mode)
            np.testing.assert_allclose(
                points.T @ (weights[:, None] * points),
                (1 + np.eye(3)) / 12,
                atol=1e-14,
                rtol=0,
            )

    def test_face(self):
        vertices = np.array([[[0, 0], [1, 0], [0, 1]], [[1, 0], [1, 1], [0, 1]]])
        xy = np.concatenate([vertices, np.zeros((2, 1, 2))], axis=1)
        pts = np.dstack([xy, np.tile([0.5, 0.5, 0.5, 0], (2, 1))])
        x, y = (peak.P @ xy / 2).transpose(2, 0, 1)
        gap = np.zeros((2, 10, 3), object)
        gap[:, :, 2] = (16 - (4 * x - 1) ** 2 - (4 * y - 1) ** 2).astype(int)
        out = face_peak(gap, 16 * 10**6, pts, np.ones(2))
        self.assertEqual((out["lower_nm"], out["upper_nm"]), (1000, 1000))
        self.assertEqual(out["xy_m"], [0.25, 0.25])
        with self.assertRaises(ValueError):
            face_peak(gap, 16, pts, np.zeros(2))

    def test_rotation(self):
        data = generate()
        self.assertLess(check(data)["ratio_upper"], 1)
        with self.assertRaises(ValueError):
            check(dict(data, factor_milli=1397))
        with self.assertRaises(ValueError):
            check(dict(data, center=[0, 0]))
        data["vertices"][3][1] = 0
        with self.assertRaises(ValueError):
            check(data)

    def test_mesh(self):
        for split in ("original", "short", "reverse"):
            m = Continuation(2, 2, diagonal=split)
            self.assertEqual(len(m.cells), 1600)
            self.assertEqual(len(m.ids), 661)
            self.assertAlmostEqual(m.w.sum(), 220)
            self.assertGreater(m.w.min(), 0)

    def test_grid(self):
        for order in [5, 6, 7]:
            a = contact.rule(2, order, 1)
            self.assertAlmostEqual(a[:, 15].sum(), 0.5)
        with self.assertRaises(ValueError):
            contact.rule(2, 4)

    @unittest.skipUnless(
        os.getenv("SC_CONTACT"), "set SC_CONTACT to the compiled kernel"
    )
    def test_native(self):
        ix = np.array([np.arange(15), np.arange(10, 25)])
        shape, w = contact.grid_rule(2, ix)
        kernel = contact.Kernel(Path(os.environ["SC_CONTACT"]), ix, contact.rule(2, 6))
        old = np.zeros((len(w), 3))
        tau = np.zeros((len(w), 2))
        rng = np.random.default_rng(648)
        try:
            for i in range(15):
                nodal = rng.normal(0, 3e-5 if i % 2 == 0 else 1.8e-4, (25, 3))
                mode = 1
                if i == 0:
                    nodal[:, 2] = -0.003
                    mode = 2
                if i == 8:
                    nodal[:, 2] = 0.001
                    mode = 3
                z = shape @ nodal
                counts = contact.partitions(old, z)
                q = contact.material(old, z, tau, counts)[0]
                expected = shape.T @ (w[:, None] * q[:, :2])
                kernel.evaluate(nodal * 0.1)
                actual = kernel.evaluate(nodal, mode)
                np.testing.assert_allclose(actual[:, :2], expected, rtol=0, atol=5e-13)
                kernel.commit()
                tau = q[:, :2]
                old = z
        finally:
            kernel.close()


if __name__ == "__main__":
    unittest.main()
