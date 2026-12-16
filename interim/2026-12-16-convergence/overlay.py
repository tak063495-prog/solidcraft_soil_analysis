"""Clip two Tet10 meshes along their actual element planes in ideal coordinates."""

import json
import math
import sys
from functools import cache
from itertools import combinations
from pathlib import Path

import numpy as np
from layers import HERE, PRIOR

# isort: split
import peak
from cell_grid import ref
from common_grid import mass

SCALE = 384


def geometry(mesh):
    coords = np.array(mesh["nodes"])
    x = np.rint(coords * SCALE).astype(np.int64)
    np.testing.assert_allclose(x / SCALE, coords, atol=3e-16, rtol=0)
    ids = ref.cells(mesh)
    p = x[ids[:, :4]]
    np.testing.assert_array_equal(peak.P @ p, 2 * x[ids])
    a, b, c = (p[:, 1:] - p[:, :1]).transpose(1, 0, 2)
    co = np.stack([np.cross(b, c), np.cross(c, a), np.cross(a, b)], axis=2)
    d = np.sum(a * co[:, :, 0], axis=1)
    assert np.all(d > 0) and np.max(abs(co)) < 10**6
    return p, co, d


def project(points, co, d, origin):
    tail = (points - origin[:, None]) @ co
    return np.concatenate(
        [d[:, None, None] - tail.sum(axis=2, keepdims=True), tail], axis=2
    )


def intersections(matrix, reverse):
    # Every vertex of a full-dimensional intersection is an input corner
    # or an input edge cut by a plane of the opposite tetrahedron.
    for t, flip in [(matrix, False), (reverse, True)]:
        unit = sum(t[0])
        rows = []
        for i, v in enumerate(t):
            r = tuple(unit * int(i == j) for j in range(4))
            row = v + r if flip else r + v
            rows.append(row)
            if min(v) >= 0:
                yield row
        for a, b in combinations(rows, 2):
            for x, y in zip(a, b, strict=True):
                if x * y >= 0:
                    continue
                row = tuple(abs(y) * r + abs(x) * s for r, s in zip(a, b, strict=True))
                if min(row) >= 0:
                    yield row


def det(t):
    (a, b, c), (d, e, f), (g, h, i) = [
        [v - u for u, v in zip(t[0][1:4], p[1:4], strict=True)] for p in t[1:]
    ]
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


@cache
def pieces(ab, ba):
    vertices = set()
    for row in intersections(ab, ba):
        d = math.gcd(*row)
        vertices.add(tuple(a // d for a in row))
    if len(vertices) < 4:
        return ()
    pts = sorted(vertices)
    den = math.lcm(*(sum(x[:4]) for x in pts))
    vs = [tuple(x * (den // sum(p[:4])) for x in p) for p in pts]
    # Cone from vertex zero to every facet that does not contain it.
    # On each facet, cone from its first vertex to the remaining edges.
    faces = {frozenset(i for i, p in enumerate(vs) if p[k] == 0) for k in range(8)}
    cells = set()
    for face in faces:
        if 0 in face or len(face) < 3:
            continue
        a = min(face)
        for other in faces:
            edge = face & other
            if a not in edge and len(edge) == 2:
                cells.add(tuple(sorted((0, a, *edge))))
    result = []
    for ids in sorted(cells):
        q = tuple(vs[i] for i in ids)
        size = abs(det(q))
        if size:
            result.append((q, den, size))
    return tuple(result)


def overlay(m, n):
    x, ca, da = geometry(m)
    y, cb, db = geometry(n)
    yl, yh = y.min(axis=1), y.max(axis=1)
    pairs = []
    for i, p in enumerate(x):
        hit = ((yl < p.max(axis=0)) & (yh > p.min(axis=0))).all(axis=1)
        pairs.extend((i, j) for j in np.flatnonzero(hit))
    ia, ib = np.array(pairs).T
    ab = project(x[ia], cb[ib], db[ib], y[ib, 0])
    ba = project(y[ib], ca[ia], da[ia], x[ia, 0])
    mask = (ab.max(axis=1) > 0).all(axis=1) & (ba.max(axis=1) > 0).all(axis=1)
    cells = []

    def rows(z):
        return tuple(map(tuple, z.tolist()))

    for i, j, a, b in zip(ia[mask], ib[mask], ab[mask], ba[mask], strict=True):
        for pts, base, size in pieces(rows(a), rows(b)):
            cells.append((i, j, pts, base, size))
    den = math.lcm(*(v[3] for v in cells))
    print("overlay", len(cells), den, pieces.cache_info(), flush=True)
    aa = np.zeros(len(x), object)
    bb = np.zeros(len(y), object)
    scale = den**3
    volumes = []
    for i, j, _, base, size in cells:
        v = size * (den // base) ** 3
        aa[i] += v
        total = v * int(da[i])
        assert total % int(db[j]) == 0
        bb[j] += total // int(db[j])
        volumes.append(total)
    assert all(k == scale for k in aa) and all(k == scale for k in bb)
    assert sum(volumes) == 6 * SCALE**3 * scale
    ia, ib = np.array([(i, j) for i, j, *_ in cells]).T
    r = (
        np.array([p for _, _, p, _, _ in cells], object)
        * np.array([den // base for _, _, _, base, _ in cells], object)[:, None, None]
    )
    assert r.min() >= 0
    for k in (0, 4):
        assert np.all(r[:, :, k : k + 4].sum(axis=2) == den)
    xyz = r[:, :, :4] @ x[ia].astype(object)
    assert np.array_equal(xyz, r[:, :, 4:] @ y[ib].astype(object))
    region = np.array(m["region_ids"])[ia]
    assert np.array_equal(region, np.array(n["region_ids"])[ib])
    w = np.array(volumes, float) / (6 * SCALE**3 * scale)
    return ia, ib, r, den, xyz.astype(float) / (SCALE * den), region, w


def values(u, mesh, ids, coords, den):
    # The midsides on every subcell use the same denominator, 2 * den.
    t = ref.cells(mesh)[ids]
    out = np.empty((len(t), 10, u.shape[1]), object)
    for i in range(0, len(t), 512):
        s = slice(i, i + 512)
        a = peak.P.astype(object) @ coords[s]
        h = np.stack(
            [
                a[:, :, j] * (2 * a[:, :, j] - 2 * den)
                if j == k
                else 4 * a[:, :, j] * a[:, :, k]
                for j, k in peak.PAIRS
            ],
            axis=2,
        )
        assert np.all(h.sum(axis=2) == (2 * den) ** 2)
        out[s] = h @ u[t[s]]
    return out


def compare(first, second, *, trace=None):
    m, u = peak.field(first)
    n, v = peak.field(second)
    ia, ib, r, den, xyz, region, w = overlay(m, n)
    U, V, D = peak.integers(u, v)
    delta = values(U, m, ia, r[:, :, :4], den)
    ref_u = values(V, n, ib, r[:, :, 4:], den)
    scale = D * (2 * den) ** 2
    delta -= ref_u
    gram = mass()
    stages = []
    for j in range(4):
        live = region == 1 if j == 3 else region > 0
        vol = w[live]
        assert abs(vol.sum() - (0.5 if j == 3 else 1.0)) < 1e-12

        def norm(x, vol=vol):
            a = x.astype(float) / scale
            return math.sqrt(np.einsum("e,ejk,ij,eik->", vol, a, gram, a))

        ix = slice(3 * j, 3 * j + 3)
        gap = delta[live, :, ix]
        row = peak.max_norm(gap, scale, xyz[live])
        if trace is not None:
            row["seam"] = trace(gap, scale, xyz[live], region[live])
        err = norm(gap)
        row.update(
            relative_l2=err / norm(ref_u[live, :, ix]),
            rms_mm=1000 * err / math.sqrt(vol.sum()),
        )
        stages.append(row)
        print(j, row, flush=True)
    return {
        "ideal_grid_ticks_per_metre": SCALE,
        "barycentric_denominator": den,
        "overlay_elements": len(r),
        "artifacts": [peak.sha(p / "result.json") for p in (first, second)],
        "stages": stages,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    root, old = map(Path, sys.argv[1:])
    report = compare(root / "z3-7-12_2", old / "inward-2-3")
    assert report["artifacts"] == [
        peak.read(HERE / "pressure.json")["z3-7-12"]["runs"][1]["artifact"],
        peak.read(PRIOR / "nc-results.json")["reference"]["artifact"],
    ]
    (root / "overlay.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
