"""Optional Chebyshev predictor for segment c only. Excluded from acceptance."""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = HERE.parent / "2026-12-16-refinement"
sys.path.insert(0, str(R))
from contact import shape_at
from scipy.fft import dctn


def field(hist, lam):
    s = shape_at(lam)
    e = np.zeros((len(lam), 2))
    a = s @ hist[0]
    for z in hist[1:]:
        b = s @ z
        inc = b - a
        # Coincident increments outside the contact have no traction.
        n = np.maximum(1, np.ceil(np.linalg.norm(inc, axis=1) / 5e-5)).astype(int)
        for j in range(n.max()):
            k = j < n
            old = a[:, 2] + (j / n) * inc[:, 2]
            new = np.where(j + 1 == n, b[:, 2], a[:, 2] + ((j + 1) / n) * inc[:, 2])
            t = np.where(
                old <= 0, 1, np.where(new < 0, new / np.minimum(new - old, -1e-30), 0)
            )
            e += inc[:, :2] * (t * k / n)[:, None]
            radius = np.maximum(-1.5 * new, 0)
            length = np.linalg.norm(e, axis=1)
            slip = (length > radius) & k
            e[slip] *= (radius[slip] / length[slip])[:, None]
        a = b
    return e


def triangle(p):
    a, b = p.T
    return np.array([a, (1 - a) * b, (1 - a) * (1 - b)]).T


def coefficients(hist, n):
    x = np.cos(np.pi * (np.arange(n) + 0.5) / n)
    lam = triangle(
        0.5 + 0.5 * np.stack(np.meshgrid(x, x, indexing="ij"), axis=-1).reshape(-1, 2)
    )
    e = field(hist, lam)
    C = dctn(e.reshape(n, n, 2), axes=(0, 1)) / (n * n)
    C[0] *= 0.5
    C[:, 0] *= 0.5
    return C
