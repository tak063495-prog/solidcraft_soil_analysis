"""Minimize the transverse residual over a short history at one fixed load."""

import numpy as np
from force_curve import transverse


class Mixer:
    """Only propose candidates. The driver reassembles the full residual before use."""

    def __init__(self):
        self.history = []

    def __call__(self, x, b, trial, res, u):
        self.history.append((x, transverse(b, u)))
        self.history = self.history[-6:]
        right = transverse(res, u)
        changes = np.column_stack([r - right for _, r in self.history])
        coeff = np.linalg.lstsq(changes, -right, rcond=1e-8)[0]
        if not np.isfinite(coeff).all() or np.linalg.norm(coeff) > 100:
            return None
        change = np.column_stack([prev - trial for prev, _ in self.history]) @ coeff
        if np.linalg.norm(change) > 40 * np.linalg.norm(trial - x):
            return None
        if np.linalg.norm(right + changes @ coeff) >= 0.95 * np.linalg.norm(right):
            return None
        return trial + change
