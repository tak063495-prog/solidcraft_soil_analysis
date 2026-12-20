"""Exercise shared input disks, including both signs and nonzero model errors."""

import unittest
from fractions import Fraction

from joint import SCALE, B, gain, majorant, norms, np, orient, support

# isort: split
from dual import box_gain


class Joint(unittest.TestCase):
    def test_support(self):
        rng = np.random.default_rng(883)
        angles = np.linspace(0, np.pi, 721)
        unit = np.column_stack([np.cos(angles), np.sin(angles)])
        improved = 0
        for _ in range(12):
            m = rng.integers(-1200, 1200, (8, 8)).astype(object)
            r = np.array([2, 5, 0, 1], object)
            for square in [Fraction(0), Fraction(7, 3)]:
                old = majorant(m, norms(m), r, square)
                new = support(m, norms(m), r, square)
                self.assertTrue(np.all(new <= old))
                improved += int(np.sum(new < old))
                for j, row in enumerate(m.reshape(4, 2, 8)):
                    y = unit @ row.astype(float)
                    exact = np.linalg.norm(y.reshape(-1, 4, 2), axis=2) @ r.astype(
                        float
                    ) + float(square) ** 0.5 * np.linalg.norm(y, axis=1)
                    self.assertLessEqual(max(exact), new[j] + 1.0e-10)
        self.assertGreater(improved, 0)

    def test_zero_and_bad_inputs(self):
        m = np.zeros((4, 4), object)
        r = np.ones(2, object)
        np.testing.assert_array_equal(support(m, norms(m), r, Fraction(1)), [0, 0])
        with self.assertRaises(ValueError):
            support(m, norms(m), -r, Fraction(1))

    def test_feedback(self):
        rng = np.random.default_rng(19)
        for _ in range(6):
            C = rng.integers(-40, 40, (4, 4)).astype(object) * int(SCALE // 500)
            D = rng.integers(-90, 90, (4, 4)).astype(object) * int(SCALE // 500)
            E = np.full((2, 2), SCALE // 25, object)
            G = E * 2
            spec = (orient(C), E, orient(D), G)
            r = np.array([60, 35], object)
            b = np.array([5, 9], object)
            square = Fraction(81)
            cap = gain(spec, r, b, square)
            self.assertTrue(np.all(cap <= box_gain(spec, r, b, square)))
            for sign in (-1, 1):
                for _ in range(60):

                    def perturb(base, err):
                        # Each 2x2 orthogonal block has spectral norm 1.
                        angles = rng.uniform(-np.pi, np.pi, (2, 2))
                        a, z = np.cos(angles), np.sin(angles)
                        unit = np.block([[a, -z], [z, a]])[
                            np.ix_([0, 2, 1, 3], [0, 2, 1, 3])
                        ]
                        return (
                            base.astype(float)
                            + unit * np.kron(err.astype(float), np.ones((2, 2)))
                        ) / float(SCALE)

                    A = perturb(C, E)
                    Q = perturb(D, G)
                    h = rng.normal(size=(2, 2))
                    h *= ((r + b).astype(float) / np.linalg.norm(h, axis=1))[:, None]
                    f = rng.normal(size=4)
                    x = np.linalg.solve(
                        np.eye(4) - sign * A, h.ravel() + 9 * f / np.linalg.norm(f)
                    )
                    self.assertTrue(
                        np.all(B * np.linalg.norm((Q @ x).reshape(2, 2), axis=1) <= cap)
                    )

    def test_scalar_extreme(self):
        I = np.eye(2, dtype=int).astype(object)
        e = np.array([[SCALE // 8]], object)
        u = np.array([7], object)
        # x=7+(1/4+1/8)x ; y=(1/2+1/8)x.
        cap = gain((I * (SCALE // 4), e, I * (SCALE // 2), e), u, u * 0, Fraction(0))
        self.assertGreaterEqual(cap[0], 7 * B)
