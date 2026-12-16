"""Exact witness checks for static support of the Griffiths section.

The optimizer is not used by the verifier. Coordinate units are rational.
All constraint and work comparisons are performed with Python integers.
"""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from airy import boundary, hct
from slope_limit import GEOMETRY, grid

# tan(20 degrees) is the root of tan(3a)^2=3 on (0.36,0.37).
UNIT = 10**15
LO = 363970234266202
HI = LO + 1
GEOM_SHA = "263ac09491784831796a5e49de04ceae434ed23e51f800f617708c54f87a73bf"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def setup(n, k):
    require(type(k) is int and 1 <= k < 10000, "invalid reduction")

    def polynomial(t):
        return (3 * t * UNIT**2 - t**3) ** 2 - 3 * UNIT**2 * (UNIT**2 - 3 * t**2) ** 2

    require(
        36 * UNIT < 100 * LO < 100 * HI < 37 * UNIT
        and polynomial(LO) < 0 < polynomial(HI),
        "invalid tangent bounds",
    )
    content = json.dumps(
        json.loads(GEOMETRY.read_bytes()),
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    )
    require(
        hashlib.sha256(content.encode()).hexdigest() == GEOM_SHA, "unexpected geometry"
    )
    return grid(n)


def quantize(values, denom):
    if not np.isfinite(values).all():
        raise ValueError("nonfinite candidate")
    return [round(denom * float(v)) for v in np.ravel(values)]


def encode_static(n, k, field):
    X, T, M = setup(n, k)
    _E, _, fixed = boundary(X, T, M)
    D = math.lcm(12 * M**3, 2**34)
    free = quantize(field[~fixed], D)
    return {"kind": "static", "n": n, "factor_milli": k, "denominator": D, "free": free}


def potentials(X, T, M, proof):
    E, ids, fixed = boundary(X, T, M)
    D = proof["denominator"]
    require(type(D) is int and D > 0 and D % (12 * M**3) == 0, "potential denominator")
    free = proof["free"]
    require(
        len(free) == np.count_nonzero(~fixed) and all(type(i) is int for i in free),
        "potential size",
    )
    y = np.zeros(len(fixed), object)
    y[~fixed] = free
    for i, (x, _) in enumerate(X.tolist()):
        p = max(0, x - 12 * M)
        if fixed[3 * i]:
            y[3 * i] = (-300 * x * x * M + 5 * p**3) * (D // (3 * M**3))
        if fixed[3 * i + 1]:
            y[3 * i + 1] = (-200 * x * M + 5 * p * p) * (D // M**2)
    for i, (a, b) in enumerate(E.tolist(), 3 * len(X)):
        if not fixed[i]:
            continue
        x = int(X[a, 0] + X[b, 0])
        p = max(0, x - 24 * M)
        y[i] = -int(X[b, 1] - X[a, 1]) * (-400 * x * M + 5 * p * p) * (D // (4 * M**3))
    return y[ids], D


def pieces(X, T, M, proof):
    """Convert rational Airy data into affine stress on each subtriangle."""
    rows, D = potentials(X, T, M, proof)
    H, h = hct()
    matrix = H.reshape(27, 12).astype(object)
    for tri, v in zip(T.tolist(), rows.tolist(), strict=True):
        p = X[tri].tolist()
        (x, z), (x1, z1), (x2, z2) = p
        a, b, c, d = x1 - x, x2 - x, z1 - z, z2 - z
        det = a * d - b * c
        require(det > 0, "reversed cell")
        lengths = []
        group = []
        for i in range(3):
            j, l = (i + 1) % 3, (i + 2) % 3
            dx, dz = p[j][0] - p[i][0], p[j][1] - p[i][1]
            ex, ez = p[l][0] - p[i][0], p[l][1] - p[i][1]
            lengths.append(dx * dx + dz * dz)
            along = (
                6 * M * (v[3 * j] - v[3 * i])
                - dx * (v[3 * j + 1] + v[3 * i + 1])
                - dz * (v[3 * j + 2] + v[3 * i + 2])
            )
            cross = 4 * M * v[9 + i] * (1 if tri[i] < tri[j] else -1)
            group.append(along * (dx * ex + dz * ez) + cross * (dx * ez - dz * ex))
        w = math.lcm(*lengths)
        r = []
        for i in range(3):
            phi, gx, gz = v[3 * i : 3 * i + 3]
            r.extend(
                [4 * w * M * phi, 4 * w * (a * gx + c * gz), 4 * w * (b * gx + d * gz)]
            )
        r.extend(group[i] * (w // lengths[i]) for i in range(3))
        Q = 3 * M
        unit = h * 4 * w * M * D * det**2 * Q
        mult = M * M * Q
        stress = (matrix @ np.array(r, object)).reshape(3, 3, 3).tolist()
        centroid = (x + x1 + x2, z + z1 + z2)
        for e, part in enumerate(stress):
            points = [(3 * p[t][0], 3 * p[t][1]) for t in (e, (e + 1) % 3)] + [centroid]
            S = []
            for (_, height), (A, B, C) in zip(points, part, strict=True):
                xx = (b * b * A + a * a * B - 2 * b * a * C) * mult
                zz = (d * d * A + c * c * B - 2 * d * c * C) * mult + 20 * height * (
                    unit // Q
                )
                xz = (d * b * A + c * a * B - (a * d + b * c) * C) * mult
                S.append((xx, zz, xz))
            yield points, S, unit


def check_static(proof):
    n, k = proof["n"], proof["factor_milli"]
    X, T, M = setup(n, k)
    F = k * (UNIT // 1000)
    scale = 3 * M
    edges = {}
    paired = free = 0
    total = 0
    max_ratio = 0
    for p, S, D in pieces(X, T, M, proof):
        fx = fz = det = 0
        for i, (xx, zz, xz) in enumerate(S):
            # Direct check on each stress component, independent of the
            # potential, element assembly and cone matrices.
            j, l = (i + 1) % 3, (i + 2) % 3
            u = p[j][1] - p[l][1]
            v = p[l][0] - p[j][0]
            det += p[i][0] * u
            fx += u * xx + v * xz
            fz += u * xz + v * zz
            t = xx + zz
            right = 20 * D * UNIT - max(t * HI, t * LO)
            left2 = ((xx - zz) ** 2 + 4 * xz * xz) * (F**2 + HI**2)
            require(right > 0 and left2 < right**2, "yield violation")
            max_ratio = max(max_ratio, math.isqrt(left2 * 10**18 // right**2) + 1)
            # Traction times the edge length on both endpoints.
            a, b = p[i], p[j]
            nx, nz = b[1] - a[1], a[0] - b[0]
            values = []
            for endpoint in (i, j) if a < b else (j, i):
                xx0, zz0, xz0 = S[endpoint]
                values.extend([xx0 * nx + xz0 * nz, xz0 * nx + zz0 * nz])
            key = (a, b) if a < b else (b, a)
            if key in edges:
                prev, den = edges.pop(key)
                require(
                    all(
                        s * den + r * D == 0 for s, r in zip(values, prev, strict=True)
                    ),
                    "traction jump",
                )
                paired += 1
            else:
                edges[key] = (values, D)
        require(det > 0 and fx == 0 and fz * scale == 20 * det * D, "body imbalance")
        total += det
    require(total == 440 * scale**2, "domain area")
    for (a, b), (v, _) in edges.items():
        if a[1] == b[1] == 0:
            continue
        if a[0] == b[0] == 0:
            require(v[1] == v[3] == 0, "wall shear")
        else:
            require(
                a[1] == b[1] == 10 * scale
                or a[0] + 2 * a[1] == b[0] + 2 * b[1] == 32 * scale,
                "extra boundary",
            )
            require(not any(v), "free traction")
            free += 1
    require(free == 30 * n and len(edges) == 60 * n, "perimeter")
    return {
        "subtriangles": 3 * len(T),
        "paired_edges": paired,
        "free_edges": free,
        "max_yield_ratio_upper": max_ratio / 1e9,
    }


def work_terms(X, T, v):
    for ids in T.tolist():
        p = X[ids].tolist()
        a, b, c = (v[i] for i in ids)
        q = [a, b, c]
        det = xx = zz = xz = 0
        for i, (x, _) in enumerate(p):
            j, l = (i + 1) % 3, (i + 2) % 3
            ux, uz = q[i]
            dx = p[j][1] - p[l][1]
            dz = p[l][0] - p[j][0]
            det += dx * x
            xx += dx * ux
            zz += dz * uz
            xz += dx * uz + dz * ux
        yield det, xx + zz, (xx - zz) ** 2 + xz**2, -20 * det * (a[1] + b[1] + c[1])


def encode_velocity(n, k, field):
    X, T, _M = setup(n, k)
    D = 10**16
    F = k * (UNIT // 1000)
    require(k >= 1000, "correction assumes sin(phi)<1/2")
    v = np.array(quantize(field, D), object).reshape(-1, 2).tolist()
    # An upward affine field adds det to div per tick, and at most det
    # to the deviatoric norm. It preserves every prescribed component.
    step = 0
    for det, tr, dev, _ in work_terms(X, T, v):
        require(det > 0, "reversed element")
        demand = math.isqrt((HI**2 * dev) // (F**2 + HI**2)) + 1
        step = max(step, (2 * (demand - tr) + det - 1) // det)
    for row, (_, z) in zip(v, X.tolist(), strict=True):
        row[1] += step * z
    return {
        "kind": "kinematic",
        "n": n,
        "factor_milli": k,
        "denominator": D,
        "lift_ticks": step,
        "velocity": v,
    }


def check_velocity(proof):
    n, k = proof["n"], proof["factor_milli"]
    X, T, M = setup(n, k)
    F = k * (UNIT // 1000)
    v = proof["velocity"]
    require(
        type(proof["denominator"]) is int and proof["denominator"] > 0, "velocity unit"
    )
    for (x, z), (u, w) in zip(X.tolist(), v, strict=True):
        require(type(u) is int and type(w) is int, "integer velocities required")
        if z == 0:
            require(u == w == 0, "base constraint")
        if x == 0:
            require(u == 0, "left roller")
    total = internal = body = 0
    for det, tr, dev, b in work_terms(X, T, v):
        require(det > 0, "nonpositive area")
        require(
            tr >= 0 and (F**2 + HI**2) * tr**2 >= dev * HI**2,
            "unbounded support function",
        )
        total += det
        internal += tr
        body += b
    require(total == 440 * M * M, "domain area")
    # Scale all work by 6*M^2*denominator*LO. LO/UNIT is below tan(20°).
    upper = 30 * M * UNIT * internal
    require(0 <= upper < body * LO, "work does not exclude equilibrium")
    return {
        "triangles": len(T),
        "work_upper_ticks": str(upper),
        "gravity_ticks": str(body * LO),
        "ratio_upper": (upper * 10**10 // (body * LO) + 1) / 1e10,
    }


def check(proof):
    if proof["kind"] == "static":
        return check_static(proof)
    if proof["kind"] == "kinematic":
        return check_velocity(proof)
    raise ValueError("unknown witness")


def save(root, path, kind, n, k):
    field = np.load(root / f"{kind}-{n}-{k}.npy", allow_pickle=False)
    proof = (encode_static if kind == "stress" else encode_velocity)(n, k, field)
    result = check(proof)
    path.mkdir(parents=True, exist_ok=True)
    file = path / f"{kind}-{n}-{k}.json.gz"
    with file.open("xb") as stream:
        stream.write(
            gzip.compress(
                json.dumps(proof, separators=(",", ":"), allow_nan=False).encode(),
                compresslevel=6,
                mtime=0,
            )
        )
    return file, result


def inspect(file):
    data = file.read_bytes()
    proof = json.loads(gzip.decompress(data))
    return {
        "sha256": hashlib.sha256(data).hexdigest(),
        "file": file.name,
        "n": proof["n"],
        "F": proof["factor_milli"] / 1000,
        "kind": proof["kind"],
        **check(proof),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", type=Path)
    for name in parser.parse_args().files:
        print(inspect(name), flush=True)
