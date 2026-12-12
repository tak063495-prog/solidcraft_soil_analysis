"""Estimate step-doubling errors on a closed Coulomb interface, without committing history.

The bulk must be linear elastic over this increment. The operators describe
the free displacement basis, the prescribed displacement rate, and signed
jump matrices at the quadrature points. The predictor never decides acceptance.
"""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Path:
    """Jump and slip increments, end traction, and its derivative with respect to jump."""

    jump: np.ndarray
    traction: np.ndarray
    plastic: np.ndarray
    tangent: np.ndarray
    dissipation: np.ndarray
    sliding: np.ndarray


@dataclass(frozen=True)
class Forecast:
    coarse: Path
    middle: Path
    fine: Path

    @property
    def work_error(self):
        return self.coarse.dissipation - (
            self.middle.dissipation + self.fine.dissipation
        )

    @property
    def error(self):
        return self.coarse.plastic - (self.middle.plastic + self.fine.plastic)


def _array(value, shape):
    a = np.asarray(value, dtype=float)
    if a.shape != shape or not np.isfinite(a).all():
        raise ValueError(f"expected finite array of shape {shape}")
    return a


def _outer(a, b):
    return a[:, :, None] * b[:, None, :]


class ClosedSlipForecast:
    """One contact correction per endpoint, for a common fixed material partition."""

    def __init__(self, *, K, P, C, w, lift, normals, kn, kt, mu, parts, max_increment):
        m = len(normals)
        dim = len(K)
        self.shape = (m, 3)
        self.n = _array(normals, self.shape)
        if not m or not np.allclose(
            np.linalg.norm(self.n, axis=1), 1, atol=1e-13, rtol=0
        ):
            raise ValueError("unit contact normals required")
        if (
            type(parts) is not int
            or not 1 <= parts <= 50000
            or not np.isfinite(max_increment)
            or max_increment <= 0
        ):
            raise ValueError("invalid contact partition")
        self.parts = parts
        self.max_increment = max_increment
        self.kn, self.kt, self.mu, w = (_array(v, (m,)) for v in (kn, kt, mu, w))
        if min(v.min() for v in (self.kn, self.kt, self.mu, w)) <= 0:
            raise ValueError("positive stiffnesses, friction and weights required")
        self.tan = np.eye(3) - _outer(self.n, self.n)
        K = _array(K, (dim, dim))
        P = _array(P, (len(P), dim))
        C = _array(C, (m, 3, dim)).reshape(3 * m, dim)
        lift = _array(lift, (dim,))
        # Condense the bulk once. The interface response is generally nonsymmetric
        # because traction components carry different quadrature weights.
        reduced = P @ K @ P.T
        influence = C @ P.T @ np.linalg.solve(reduced, P)
        self.response = -(influence @ C.T) * np.repeat(w, 3)
        self.imposed = (C @ lift - influence @ (K @ lift)).reshape(self.shape)

    def path(self, traction, delta):
        """Endpoint, incremental plastic slip and exact active-branch derivative."""
        q = _array(traction, self.shape)
        delta = _array(delta, self.shape)
        if np.any(np.linalg.norm(delta, axis=1) > self.parts * self.max_increment):
            raise ValueError("increment would require more contact substeps")
        n = self.n
        p0 = np.sum(q * n, axis=1)
        dp = self.kn * np.sum(delta * n, axis=1)
        if (p0 >= 0).any() or (p0 + dp >= 0).any():
            raise ValueError("forecast requires closed contact throughout")
        shear = q - p0[:, None] * n
        if (
            np.linalg.norm(shear, axis=1) > -self.mu * p0 + 1e-12 * (1 - self.mu * p0)
        ).any():
            raise ValueError("parent traction exceeds Coulomb limit")
        dt = (self.tan @ delta[:, :, None])[:, :, 0]
        incr = self.kt[:, None] * dt / self.parts
        slope = self.kt[:, None, None] * self.tan / self.parts
        D = np.zeros_like(slope)
        plastic = np.zeros_like(delta)
        dissipation = np.zeros(len(q))
        for k in range(1, self.parts + 1):
            t = k / self.parts
            limit = -self.mu * (p0 + t * dp)
            trial = shear + incr
            mag = np.linalg.norm(trial, axis=1)
            slip = mag > limit
            D = D + slope
            shear = trial.copy()
            if slip.any():
                unit = trial[slip] / mag[slip, None]
                radius = limit[slip, None]
                shear[slip] = radius * unit
                amount = (mag[slip] - limit[slip]) / self.kt[slip]
                plastic[slip] += amount[:, None] * unit
                dissipation[slip] += limit[slip] * amount
                # The normal increment changes the projection radius too.
                free = np.eye(3) - _outer(unit, unit)
                D[slip] = (radius / mag[slip, None])[:, :, None] * (free @ D[slip]) - (
                    t * self.mu[slip] * self.kn[slip]
                )[:, None, None] * _outer(unit, n[slip])
        end = shear + (p0 + dp)[:, None] * n
        tangent = D + self.kn[:, None, None] * _outer(n, n)
        if not all(np.isfinite(x).all() for x in (end, plastic, tangent, dissipation)):
            raise ValueError("nonfinite contact prediction")
        return Path(delta, end, plastic, tangent, dissipation, slip)

    def _solve(self, tangent, rhs):
        A = self.response.reshape(rhs.size, -1, 3)
        product = np.einsum("iqj,qjk->iqk", A, tangent).reshape(self.response.shape)
        return np.linalg.solve(np.eye(rhs.size) - product, rhs.ravel()).reshape(
            self.shape
        )

    def _sliding(self, sliding):
        flags = np.asarray(sliding)
        if flags.shape != (len(self.n),) or flags.dtype != np.bool_:
            raise ValueError("one sliding flag per contact required")
        return flags

    def rate(self, traction, sliding):
        """One-sided parent jump rate, with unloading decided by the outgoing rate."""
        q = _array(traction, self.shape)
        active = self._sliding(sliding)
        n = self.n
        p = (q * n).sum(1)
        shear = q - p[:, None] * n
        tau = np.linalg.norm(shear, axis=1)
        margin = tau + self.mu * p
        tol = 32 * np.finfo(float).eps * np.maximum(tau, 1.0)
        if (
            (p >= 0).any()
            or (margin > tol).any()
            or (active & (abs(margin) > tol)).any()
        ):
            raise ValueError("inconsistent closed parent state")
        yielding = (tau > 0) & (abs(margin) <= tol)
        unit = shear / np.where(tau > 0, tau, 1)[:, None]
        stick = (
            self.kn[:, None, None] * _outer(n, n) + self.kt[:, None, None] * self.tan
        )
        outward = self.kt[:, None] * unit + (self.mu * self.kn)[:, None] * n
        slide = stick - _outer(unit, outward)
        for _ in range(len(n) + 1):
            tangent = np.where(active[:, None, None], slide, stick)
            rate = self._solve(tangent, self.imposed)
            next_active = yielding & ((outward * rate).sum(1) > 0)
            if np.array_equal(active, next_active):
                return rate
            active = next_active
        raise ValueError("parent active set did not stabilize")

    def first_event(self, traction, sliding, forecast, progress, guard):
        """First eligible closed friction switch on the predicted two half chords."""
        if (
            not 0 <= guard
            or not 0 < progress
            or not np.isfinite([guard, progress]).all()
        ):
            raise ValueError("invalid resolution or progress")
        q = _array(traction, self.shape)
        active = self._sliding(sliding)
        best = None
        for half, step in enumerate((forecast.middle, forecast.fine)):
            for i in np.flatnonzero(active != step.sliding):
                n = self.n[i]
                p = q[i] @ n
                shear = q[i] - p * n
                dg = step.jump[i] @ n
                ds = self.kt[i] * (step.jump[i] - dg * n)

                def margin(s):
                    return np.linalg.norm(shear + s * ds) + self.mu[i] * (
                        p + self.kn[i] * s * dg
                    )

                if active[i]:
                    # Convex elastic chord entirely inside the cone: unload at start.
                    if margin(1) <= 0:
                        continue
                    local = 0.5
                else:
                    if margin(0) >= 0 or margin(1) <= 0:
                        continue
                    lo, hi = 0.0, 1.0
                    for _ in range(48):
                        mid = (lo + hi) * 0.5
                        if margin(mid) > 0:
                            hi = mid
                        else:
                            lo = mid
                    local = (lo + hi) * 0.5
                offset = (half + local) * progress * 0.5
                if (
                    guard < offset
                    and guard < progress - offset
                    and (best is None or offset < best[0])
                ):
                    best = (float(offset), int(i))
            q, active = step.traction, step.sliding
        return best

    def predict(self, traction, delta, progress, *, correct=True):
        """Use the parent tangent jump increment as an initial estimate.

        J = imposed * progress + response @ (q(J) - q_parent).
        Correct the midpoint first, then start the second half at that state.
        The returned fine path stores the second half increment relative to the midpoint.
        """
        q = _array(traction, self.shape)
        delta = _array(delta, self.shape)
        if not np.isfinite(progress) or progress <= 0:
            raise ValueError("positive progress increment required")

        def endpoint(at, guess, start=0.0, parent=q):
            trial = self.path(parent, guess - start)
            if not correct:
                return trial
            defect = (at * self.imposed - guess).ravel() + self.response @ (
                trial.traction - q
            ).ravel()
            change = self._solve(trial.tangent, defect)
            return self.path(parent, guess + change - start)

        coarse = endpoint(progress, delta)
        middle = endpoint(progress / 2, delta / 2)
        fine = endpoint(progress, delta, middle.jump, middle.traction)
        return Forecast(coarse, middle, fine)
