"""Diagnostic plane-strain P2 displacement path on the Griffiths footprint."""

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / "2026-12-16-priorities"))
from limit_proof import require, setup
from slope_limit import TAN

E = 100000.0
NU = 0.3
MU = E / (2 * (1 + NU))
LAM = 2 * MU * NU / (1 - 2 * NU)
# In-plane compression-positive engineering strain (xx,zz,xz).
# Keep the transverse stress as an independent history component.
CE = np.array(
    [[LAM + 2 * MU, LAM, 0], [LAM, LAM + 2 * MU, 0], [0, 0, MU], [LAM, LAM, 0]]
)
BASE = np.array(
    [
        [0.5, 0.5, 0.0, 0.0],
        [0.5, -0.5, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]
)


class NoReturn(ValueError):
    """Zero dilation cannot relax this tensile mean stress."""


def return_map(trial, F, *, tangent=True, trial_jac=None):
    """Exact nonassociated return with zero dilation. Stress order xx,zz,xz,yy."""
    s = TAN / math.hypot(TAN, F)
    A, B, C = 1 - s, 1 + s, 20 / math.hypot(TAN, F)
    mean, dev, tau, y = (trial @ BASE.T).T
    r = np.hypot(dev, tau)
    princ = np.column_stack((mean + r, mean - r, y))
    f = A * princ.max(axis=1) - B * princ.min(axis=1) - C
    live = f > 1e-11
    sigma = trial.copy()
    jac = np.broadcast_to(CE[:3], (len(trial), 3, 3)).copy() if tangent else None
    if trial_jac is not None:
        require(
            tangent and trial_jac.shape == (len(trial), 4, 3),
            "invalid substep derivative",
        )
        jac = trial_jac.copy()
    if not live.any():
        return sigma, jac, 0
    P = princ[live]
    order = np.argsort(-P, axis=1)
    e = np.take_along_axis(P, order, axis=1)
    trial_hi, mid, trial_lo = e.T
    total = e.sum(axis=1)
    step = f[live] / 2
    hi, lo = trial_hi - step, trial_lo + step
    cap = hi < mid
    floor = lo > mid
    if np.any(total < -3 * C / (B - A) - 1e-9):
        raise NoReturn("inadmissible tension at zero dilation")
    # Constant trace and f=0 determine each return to a repeated eigenvalue.
    sol = np.column_stack([hi, mid, lo])
    h = (C + B * total[cap]) / (A + 2 * B)
    sol[cap] = np.column_stack([h, h, total[cap] - 2 * h])
    l = (A * total[floor] - C) / (2 * A + B)
    sol[floor] = np.column_stack([total[floor] - 2 * l, l, l])
    require(
        (sol[:, 0] >= sol[:, 1] - 1e-8).all() and (sol[:, 1] >= sol[:, 2] - 1e-8).all(),
        "invalid return",
    )
    back = np.argsort(order, axis=1)
    p, q, _ = np.take_along_axis(sol, back, axis=1).T
    tiny = r[live] < 1e-12
    cos = np.divide(dev[live], r[live], out=np.ones_like(p), where=~tiny)
    sin = np.divide(tau[live], r[live], out=np.zeros_like(p), where=~tiny)
    m0 = (p + q) / 2
    rr = (p - q) / 2
    sigma[live] = np.column_stack(
        [
            m0 + rr * cos,
            m0 - rr * cos,
            rr * sin,
            np.take_along_axis(sol, back, axis=1)[:, 2],
        ]
    )
    if tangent:
        H = np.broadcast_to(
            np.array([[1 - A / 2, 0, B / 2], [0, 1, 0], [A / 2, 0, 1 - B / 2]]),
            (len(P), 3, 3),
        ).copy()
        H[cap] = np.array([B, B, A])[:, None] / (A + 2 * B)
        H[floor] = np.array([B, A, A])[:, None] / (2 * A + B)
        I = np.arange(len(P))[:, None, None]
        H = H[I, back[:, :, None], back[:, None, :]]
        if trial_jac is not None:
            dp, dd, ds, dy = (BASE @ trial_jac[live]).transpose(1, 0, 2)
        else:
            dp, dd, ds, dy = BASE @ CE
        dr = cos[:, None] * dd + sin[:, None] * ds
        deriv = np.stack([dp + dr, dp - dr, np.broadcast_to(dy, dr.shape)], axis=1)
        dh, dl, out_of_plane = (H @ deriv).transpose(1, 0, 2)
        dm = (dh + dl) / 2
        rad = (dh - dl) / 2
        angle = np.divide(rr, r[live], out=np.zeros_like(rr), where=~tiny)[:, None] * (
            cos[:, None] * ds - sin[:, None] * dd
        )
        ddev = cos[:, None] * rad - sin[:, None] * angle
        if trial_jac is not None:
            jac[live, 3, :] = out_of_plane
        jac[live, :3, :] = np.stack(
            [dm + ddev, dm - ddev, sin[:, None] * rad + cos[:, None] * angle], axis=1
        )
    return sigma, jac, int(live.sum())


def quadrature(order):
    if order == "midpoints":
        return ((1 - np.eye(3)) / 2, np.full(3, 1 / 3))
    if order == 2:
        return (np.eye(3) * 0.5 + 1 / 6, np.full(3, 1 / 3))
    if order == 4:
        # Two symmetric three-point orbits. All weights are positive.
        a = np.array([0.445948490915965, 0.091576213509771])
        points = np.concatenate([x + (1 - 3 * x) * np.eye(3) for x in a])
        return points, np.repeat([0.223381589678011, 0.109951743655322], 3)
    if order == "vertex":
        return np.vstack([np.eye(3), np.full(3, 1 / 3)]), np.array(
            [1.0, 1.0, 1.0, 9.0]
        ) / 12
    if order != 5:
        raise ValueError("quadrature")
    rows = [[1 / 3] * 3]
    weights = [0.225]
    for a, b, w in (
        (0.059715871789770, 0.470142064105115, 0.132394152788506),
        (0.797426985353087, 0.101286507323456, 0.125939180544827),
    ):
        for i in range(3):
            rows.append(np.roll([a, b, b], i))
            weights.append(w)
    return np.array(rows), np.array(weights)


def retriangulate(n, *, stagger, quarter=False):
    """Delaunay variants retaining all 661 benchmark locations and exterior edges."""
    from scipy.spatial import Delaunay

    require(n == 4, "new layouts require the 6,400 element benchmark")
    a, original, d = setup(n, 1350)
    require(not quarter or stagger, "quarter shift requires staggered rows")
    scale = 8 if quarter else 4
    a = a * scale
    d *= scale
    initial = a.copy()
    rows = range(1, 40, 2) if stagger else ()
    for row in rows:
        line = np.flatnonzero(a[:, 1] == row * d // 4)
        ids = line[np.argsort(a[line, 0])]
        x = a[ids, 0]
        require(len(x) == 81 and np.all(np.diff(x) > 0), "unexpected row")
        a[ids[1:-1], 0] += (x[2:] - x[1:-1]) // (4 if quarter else 2)
    cells = Delaunay(a).simplices.astype(np.int64)
    delta = a[cells[:, 1:]] - a[cells[:, :1]]
    det = delta[:, 0, 0] * delta[:, 1, 1] - delta[:, 0, 1] * delta[:, 1, 0]
    require(det.min() >= 0 and int(det.sum()) == 440 * d * d, "unexpected area")
    cells = cells[det > 0]
    require(
        len(cells) == 6400 and len(np.unique(cells)) == len(a),
        "incomplete triangulation",
    )

    def boundary(tri):
        edges = np.stack((tri, np.roll(tri, -1, axis=1)), axis=2).reshape(-1, 2)
        undirected = np.sort(edges, axis=1)
        _, inv, counts = np.unique(
            undirected, return_inverse=True, return_counts=True, axis=0
        )
        inv = inv.ravel()
        balance = np.bincount(inv, weights=np.sign(edges[:, 1] - edges[:, 0]))
        require(
            counts.max() == 2 and not np.any(balance[counts == 2]),
            "nonconforming edges",
        )
        return {tuple(v) for v in edges[counts[inv] == 1]}

    exterior = boundary(original)
    require(boundary(cells) == exterior, "changed exterior edges")
    ids = np.array(sorted({i for edge in exterior for i in edge}))
    np.testing.assert_array_equal(a[ids], initial[ids])
    return a, cells, d


class Plane:
    def __init__(self, n, order, *, diagonal="original"):
        if diagonal in ("delaunay", "staggered", "quarter"):
            a, t, M = retriangulate(
                n, stagger=diagonal != "delaunay", quarter=diagonal == "quarter"
            )
        else:
            a, t, M = setup(n, 1350)
        if diagonal not in ("original", "staggered", "delaunay", "quarter"):
            require(diagonal in ("reverse", "short"), "unknown triangulation")
            t = t.copy()
            left, right = t[::2], t[1::2]
            np.testing.assert_array_equal(left[:, [0, 2]], right[:, :2])
            i, j, k = left.copy().T
            l = right[:, 2].copy()
            change = (
                np.ones(len(i), bool)
                if diagonal == "reverse"
                else (
                    ((a[j] - a[l]) ** 2).sum(axis=1) < ((a[i] - a[k]) ** 2).sum(axis=1)
                )
            )
            left[change] = np.column_stack([i, j, l])[change]
            right[change] = np.column_stack([j, k, l])[change]
        self.diagonal = diagonal
        edges = np.sort(np.stack([t, np.roll(t, -1, axis=1)], axis=2), axis=2)
        edge, inv = np.unique(edges.reshape(-1, 2), axis=0, return_inverse=True)
        self.coords = np.vstack([a / M, a[edge].mean(axis=1) / M])
        self.cells = np.column_stack([t, len(a) + inv.reshape(-1, 3)])
        x, z = self.coords.T
        self.free = np.column_stack([(x != 0) & (z != 0), z != 0]).ravel()
        l, w = quadrature(order)
        p = a[t] / M
        edge_map = p[:, 1:] - p[:, :1]
        area = np.linalg.det(edge_map) / 2
        require(np.all(area > 0), "inverted triangle")
        grad = np.array([[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]]) @ np.linalg.inv(
            edge_map
        ).transpose(0, 2, 1)
        grad = grad[:, None]
        di = l[None, :, :, None]
        d = np.concatenate(
            [
                (4 * di - 1) * grad,
                4 * (di * np.roll(grad, -1, axis=2) + np.roll(di, -1, axis=2) * grad),
            ],
            axis=2,
        )
        b = np.zeros((*d.shape[:2], 3, 12))
        b[:, :, 0, ::2] = -d[:, :, :, 0]
        b[:, :, 1, 1::2] = -d[:, :, :, 1]
        b[:, :, 2, ::2] = -d[:, :, :, 1]
        b[:, :, 2, 1::2] = -d[:, :, :, 0]
        dofs = (2 * self.cells[:, :, None] + np.arange(2)).reshape(-1, 12)
        mat = sparse.csr_matrix(
            (
                b.ravel(),
                np.repeat(dofs, len(w) * 3, axis=0).ravel(),
                np.arange(0, b.size + 1, 12),
            ),
            shape=(b.size // 12, 2 * len(x)),
        )
        mat.eliminate_zeros()
        self.B = mat[:, self.free]
        self.BT = self.B.T.tocsr()
        self.w = (area[:, None] * w).reshape(-1, 1)
        body = np.zeros_like(self.coords)
        np.add.at(body[:, 1], self.cells[:, 3:], -20 * area[:, None] / 3)
        require(
            abs(body.sum() + 4400) < 1e-8 and abs(self.w.sum() - 220) < 1e-10,
            "inconsistent weight",
        )
        self.load = body.ravel()[self.free]
        self.norm = np.linalg.norm(self.load)
        lookup = {
            tuple(row): i
            for i, row in enumerate(np.rint(self.coords * 1000000).astype(int))
        }
        ref = json.loads((ROOT / "tests/data/griffiths_2d_reference.json").read_bytes())
        loc = np.array([row[1:3] for row in ref["nodes"]])
        self.ids = np.array(
            [lookup[tuple(row)] for row in np.rint(loc * 1000000).astype(int)]
        )
        np.testing.assert_allclose(self.coords[self.ids], loc, atol=1e-12, rtol=0)
        self.target = np.array(ref["displacement_xz_m"])

    def full(self, free):
        u = np.zeros(self.coords.size)
        u[self.free] = free
        return u.reshape(-1, 2)

    def stiffness(self, D):
        m = len(D)
        C = sparse.bsr_matrix(
            (D * self.w[:, :, None], np.arange(m), np.arange(m + 1)),
            shape=(3 * m, 3 * m),
        )
        K = self.BT @ (C @ self.B)
        return splu(K.tocsc(), permc_spec="MMD_AT_PLUS_A")

    def evaluate(self, v, prior, load, F, tangent):
        st = (self.B @ v).reshape(-1, 3)
        trial = prior + st @ CE.T
        stress, D, plastic = return_map(trial, F, tangent=tangent)
        residual = self.BT @ (self.w * stress[:, :3]).ravel() - load * self.load
        return (
            np.linalg.norm(residual) / self.norm,
            residual,
            stress,
            D,
            plastic,
            np.linalg.norm(st, axis=1).max(),
        )

    def solve(self, F, steps, out, strategy="full", targets=None, *, subdivide=False):
        require(
            np.isfinite(F) and F > 0 and 1 <= steps <= 2**16,
            "invalid factor or nominal increment",
        )
        require(strategy in ("full", "monotone"), "unknown search strategy")
        stress = np.zeros((len(self.w), 4))
        u = np.zeros(len(self.load))
        pred = np.zeros_like(u)
        p = 0.0
        it = 0
        progress = []
        history = []
        h = 1 / steps
        if targets is not None:
            require(
                np.ndim(targets) == 1
                and len(targets) > 0
                and np.all(np.diff(targets, prepend=0.0) > 0)
                and np.max(np.diff(targets, prepend=0.0)) <= 1 / steps + 1e-15
                and targets[-1] <= 1,
                "invalid schedule",
            )
            targets = list(targets)
        while p < 1:
            if targets is not None and len(history) == len(targets):
                break
            t = min(1.0, p + h) if targets is None else float(targets[len(history)])
            incr = (t - p) * pred
            for j in range(24 if strategy == "monotone" else 36):
                gap = math.inf
                try:
                    gap, res, sig, D, count, strain = self.evaluate(
                        incr, stress, t, F, True
                    )
                except NoReturn:
                    break
                if gap < 1e-9:
                    break
                du = self.stiffness(D).solve(-res)
                it += 1
                for b in range(12):
                    cand = incr + du / 2**b
                    try:
                        nxt = self.evaluate(cand, stress, t, F, False)[0]
                    except NoReturn:
                        continue
                    # Permit a Newton step to cross a nonsmooth active-set
                    # boundary. Only converged states enter the history.
                    if (
                        strategy == "full" and j < 20 and nxt < gap * 20
                    ) or nxt < gap * (1 - 1e-4 / 2**b):
                        incr = cand
                        break
                else:
                    break
            else:
                gap = math.inf
            if gap >= 1e-9:
                if targets is not None:
                    if subdivide and (t - p) / 2 >= 1 / 2**16:
                        targets.insert(len(history), (p + t) / 2)
                        continue
                    break
                h /= 2
                if h < 1 / 2**16:
                    print("stopped", p, gap, it, flush=True)
                    break
                continue
            u += incr
            pred = incr / (t - p)
            p = t
            stress = sig
            history.append(u.copy())
            progress.append([p, gap, count, strain, j])
            print(p, gap, it, count, strain, j, flush=True)
            h = min(1 / steps, h * 2)
        np.savez_compressed(
            out,
            coords=self.coords,
            cells=self.cells,
            free=self.free,
            load=self.load,
            u=np.array(history).reshape(len(history), len(self.load)),
            progress=np.array(progress).reshape(len(history), 5),
            stress=stress,
            ids=self.ids,
        )
        disp = self.full(u)[self.ids]
        print(
            "end",
            p,
            it,
            np.linalg.norm(disp - self.target) / np.linalg.norm(self.target)
            if p == 1 and F == 1.35
            else "different reference strength"
            if p == 1
            else "partial",
            flush=True,
        )
        return p


if __name__ == "__main__":
    q = argparse.ArgumentParser()
    q.add_argument("out", type=Path)
    q.add_argument("n", type=int)
    q.add_argument("order", type=int)
    q.add_argument("steps", type=int)
    q.add_argument("--factor", type=float, default=1.35)
    q.add_argument("--strategy", choices=("full", "monotone"), default="full")
    q.add_argument(
        "--match",
        type=Path,
        help="exact load sequence from a completed or partial diagnostic path",
    )
    q.add_argument(
        "--subdivide",
        action="store_true",
        help="allow extra substeps between prescribed loads",
    )
    opt = q.parse_args()
    if opt.subdivide and not opt.match:
        q.error("--subdivide requires --match")
    targets = None
    if opt.match:
        with np.load(opt.match, allow_pickle=False) as saved:
            targets = saved["progress"][:, 0]
    p = Plane(opt.n, opt.order).solve(
        opt.factor, opt.steps, opt.out, opt.strategy, targets, subdivide=opt.subdivide
    )
    if p != (1 if targets is None else targets[-1]):
        raise SystemExit("incomplete schedule, saved converged increments only")
