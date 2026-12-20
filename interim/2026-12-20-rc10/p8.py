"""Re-equilibrate the P8 trajectory with positive, moment-matched weights."""

import hashlib
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-20-rc7"))
import active_contact as ac

# isort: split
from active_contact import KN, KT, require, sp
from traction_replay import P8, SLIP, active_rule
from traction_rule import shape_at

# isort: split
from reference_fields import saved


def positive_rule(lam, w, n):
    require(8 <= n <= 32, "degree")
    moments = np.array(
        [
            math.comb(n, i)
            * math.comb(n - i, j)
            * lam[:, 0] ** i
            * lam[:, 1] ** j
            * lam[:, 2] ** (n - i - j)
            for i in range(n + 1)
            for j in range(n + 1 - i)
        ]
    )
    exact = 1 / ((n + 1) * (n + 2))
    coeff, _, rank, _ = np.linalg.lstsq(
        moments * np.sqrt(w), exact - moments @ w, rcond=None
    )
    u = w + np.sqrt(w) * coeff
    require(rank == len(moments) and min(u) > 0, "rank or sign")
    np.testing.assert_allclose(moments @ u, exact, rtol=0, atol=2e-14)
    return u


def setup(side, n, rule):
    state = list(ac.problem(side, 3))
    g = state[0]
    _, _, _, ids, other, ix, xy, _ = sp.chain.sources(g, side)
    path = P8 / side / "slip.npz"
    require(hashlib.sha256(path.read_bytes()).hexdigest() == SLIP[side], "wrong P8")
    with np.load(path, allow_pickle=False) as data:
        pt = data["position"][:, :2]
        parent = data["parent"]
        given = data["weight"]
    h, w = active_rule(pt, parent, given, ix)
    np.testing.assert_allclose(h @ xy, pt, atol=2e-14, rtol=0)
    require(rule in ("single", "mirror", "split", "double", "quarter"), "scheme")
    cells = [np.eye(3)]
    for _ in range({"split": 1, "double": 1, "quarter": 2}.get(rule, 0)):
        children = []
        for u, v, z in cells:
            a, b, c = (u + v) / 2, (v + z) / 2, (z + u) / 2
            children.extend(
                [np.array(t) for t in ((u, a, c), (a, v, b), (c, b, z), (a, b, c))]
            )
        cells = children
    if rule in ("mirror", "double"):
        cells = cells + [cell[::-1] for cell in cells]
    versions = [np.zeros_like(h) for _ in cells]
    for face in (0, 1):
        selected = parent == face
        x, y = pt[selected].T
        lam = np.column_stack((1 - np.maximum(x, y), abs(x - y), np.minimum(x, y)))
        if n > 8:
            w[selected] = positive_rule(lam, given[selected], n)
        for values, cell in zip(versions, cells, strict=True):
            values[np.ix_(selected, ix[face])] = shape_at(lam @ cell)
    h = np.vstack(versions)
    w = np.tile(w / len(versions), len(versions))
    require(min(w) > 0 and abs(w.sum() - 1) < 2e-14, "area")
    np.testing.assert_allclose(h.T @ (w[:, None] * h), state[7], rtol=0, atol=4e-14)
    state[4:6] = h, w
    return tuple(state), (ids, other, ix)


def solve(side, n, rule, last):
    state, layout = setup(side, n, rule)
    g, _clock, E, free, h, w, _, M, fixed, _ = state
    data = []
    K = g.k + E.T @ np.kron(M, np.diag([KT, KT, KN])) @ E
    inv = np.linalg.solve(K[np.ix_(free, free)], np.eye(600))
    transfer = KT * inv @ E[:, free].T
    H = E[:, free] @ transfer
    slip = np.zeros((len(w), 2))
    prev = old = None
    for j in range(829, last + 1):
        u = fixed[j - 1].copy()
        u[free] = inv @ (g.load - g.initial - K @ u)[free]
        initial = E @ u
        y = initial if prev is None else prev + initial - old
        for it in range(16):
            new, f, D = ac.correction(h, w, y, slip)
            res = y - initial - H @ f
            if max(abs(res)) < 5e-18:
                break
            y -= np.linalg.solve(np.eye(75) - H @ D, res)
        else:
            raise ValueError("failed solve")
        u[free] += transfer @ f
        prev, old = E @ u, initial
        slip = new
        data.append(u)
    return np.array(data), state, layout


def check(data, state):
    g, clock, E, free, h, w, _, _, fixed, _ = state
    require(data.shape[1:] == (750,) and np.isfinite(data).all(), "trajectory")
    np.testing.assert_array_equal(data[:, ~free], fixed[828 : 828 + len(data), ~free])
    old = None
    errors = []
    for j, u in enumerate(data, 829):
        point = h @ (E @ u).reshape(25, 3)
        require(clock[j - 1, 0] == 1 and max(point[:, 2]) < 0, "different phase")
        if old is None:
            require(
                np.all(np.linalg.norm(point[:, :2], axis=1) < -ac.RATIO * point[:, 2]),
                "initial slip",
            )
            q = point * np.array([KT, KT, KN])
        else:
            require(
                np.max(np.linalg.norm(point - old, axis=1)) <= clock[j - 1, 2],
                "multiple substeps",
            )
            q, _, _ = ac.material(old, point, q[:, :2], np.ones(len(w), int))
        r = g.k @ u + g.initial - g.load + E.T @ (h.T @ (w[:, None] * q)).ravel()
        errors.append(float(np.linalg.norm(r[free]) / np.linalg.norm(g.load)))
        old = point
    require(max(errors) < 1e-10, "force")
    return errors


def fields(base, side, last, data, layout):
    c = sp.chain
    g = c.geometry()
    header = c.sources(g, side)
    free = np.isnan(g.constraint)
    key, raw = saved(base, side, layout[2], header[2], free)
    hist, head = sp.chain_to(last)
    weights = sp.restrictions()
    frames = {}
    for j, u in enumerate(data, 829):
        v = raw[j - 1]
        radius = 0
        if j >= 830:
            row = hist[j]["sides"][side]
            if j > 830:
                require(row["record"] == key, "base")
            v, _ = c.move(v, free, row["correction"])
            radius = row["corrected_error_upper"]
        frames[j] = sp.boxes(
            sp.centers(u, layout), sp.centers(v, layout), radius, weights
        )
    return frames, head


def screen(base, side):
    for rule in ("single", "mirror"):
        for degree in (8, 12, 16, 20, 24):
            try:
                data, state, layout = solve(side, degree, rule, 864)
                ratios = check(data, state)
                frames, _ = fields(base, side, 864, data, layout)
                row = next(sp.band(frames, 864, 864, 7))
                print(
                    rule, degree, len(state[5]), max(ratios), row["field"], flush=True
                )
            except ValueError as exc:
                if "rank or sign" not in str(exc):
                    raise
                print(rule, degree, "not positive", flush=True)


if __name__ == "__main__":
    screen(Path(sys.argv[1]), sys.argv[2])
