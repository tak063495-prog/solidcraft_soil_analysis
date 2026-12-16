"""Continuous vertical difference on the lower seam, including non-nodal extrema."""

import json
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from layers import PRIOR, cell_audit, surface


# Tri6 basis order 0,1,2,01,12,20. Positions are integers in 1/24 m.
def tessellation(n=12):
    if 12 % n or n % 2:
        raise ValueError("even divisor of twelve required")
    rows = []
    for i, j in np.ndindex(n, n):
        a, b = int(i >= n // 2), int(j >= n // 2)

        def pos(u, v, i=i, j=j, a=a, b=b):
            return np.array([i + (a ^ u), j + (b ^ v)]) * (24 // n)

        for p in ((pos(0, 0), pos(1, 0), pos(1, 1)), (pos(0, 0), pos(1, 1), pos(0, 1))):
            rows.append(np.vstack([p, (p + np.roll(p, -1, axis=0)) // 2]))
    return np.array(rows)


def pullback(face, t):
    xy = np.asarray(face["xy"])
    ticks = np.rint(24 * xy).astype(int)
    np.testing.assert_allclose(xy, ticks / 24, atol=2e-16, rtol=0)
    u = np.array([[Q(v) for v in row] for row in face["settlement_mm"]], object)
    data = np.empty((len(t), 6, 4), object)
    assigned = np.zeros(len(t), bool)
    # Solve barycentric coordinates by Cramer's rule. Include *all*
    # corner and midside nodes in the coverage test for each subtriangle.
    for ids in face["faces"]:
        a, b, c = ticks[ids[:3]]
        np.testing.assert_array_equal(2 * ticks[ids[3:]], [a + b, b + c, c + a])
        mat = np.stack([b - a, c - a])
        (x, y), (z, w) = mat.tolist()
        det = x * w - y * z
        if not det:
            raise ValueError("zero area")
        r = (t - a) @ np.array([[w, -y], [-z, x]]) * int(np.sign(det))
        d = abs(det)
        l = np.concatenate([d - r.sum(axis=2, keepdims=True), r], axis=2)
        inside = l.min(axis=(1, 2)) >= 0
        assert inside.any() and not assigned[inside].any()
        assigned[inside] = True
        m = l[inside]
        basis = np.concatenate(
            [m * (2 * m - d), 4 * m * np.roll(m, -1, axis=2)], axis=2
        )
        assert np.all(basis.sum(axis=2) == d * d)
        data[inside] = basis.astype(object) @ u[ids] / (d * d)
    assert assigned.all()
    np.testing.assert_allclose(
        data.astype(float),
        surface.interpolate(face, t.reshape(-1, 2) / 24).reshape(data.shape),
        rtol=0,
        atol=1e-11,
    )
    return data


def candidates(v):
    # u(r,s)=a+b*r+c*s+d*r²+e*r*s+f*s²
    a, h, k, l, m, n = v
    d, f = 2 * (h + a - 2 * l), 2 * (k + a - 2 * n)
    b, c = h - a - d, k - a - f
    e = 4 * m - 4 * a - 2 * b - 2 * c - d - f

    def evaluate(r, s):
        return abs(a + b * r + c * s + d * r * r + e * r * s + f * s * s), r, s

    for pt in [(0, 0), (1, 0), (0, 1)]:
        yield evaluate(*pt)
    for i, j, mid, point in (
        (a, h, l, lambda t: (t, 0)),
        (a, k, n, lambda t: (0, t)),
        (h, k, m, lambda t: (1 - t, t)),
    ):
        quad = 2 * (i + j - 2 * mid)
        if quad:
            t = (quad + i - j) / (2 * quad)
            if 0 < t < 1:
                yield evaluate(*point(t))
    det = 4 * d * f - e * e
    if det:
        r = (e * c - 2 * f * b) / det
        s = (e * b - 2 * d * c) / det
        if r > 0 and s > 0 and r + s < 1:
            yield evaluate(r, s)
    # A singular Hessian can only have an entire stationary line or plane.
    # Any such extremum is attained on the boundary as well.


def peak_value(values, t):
    q, i, r, s = max(
        (q, i, r, s) for i, row in enumerate(values) for q, r, s in candidates(row)
    )
    a, b, c = t[i, :3]
    x = a + r * (b - a) + s * (c - a)
    return {
        "lower_nm": math.floor(q * 10**6),
        "upper_nm": math.ceil(q * 10**6),
        "xy_m": (x.astype(float) / 24).tolist(),
    }


def compare(root):
    fields = cell_audit.read(root / "faces.json")
    results = cell_audit.read(root / "pressure.json")
    baseline = cell_audit.read(PRIOR / "nc-results.json")["layouts"]["inward-2"]
    t = tessellation()
    ref = pullback(fields["reference"], t)
    output = {}
    for name, record in [("inward-2", baseline), *results.items()]:
        data = []
        cases = []
        for j, row in enumerate(record["runs"], 1):
            u = pullback(fields[name + "_" + str(j)], t)
            data.append(u)
            cases.append(
                {
                    "elements": row["elements"],
                    "artifact": row["artifact"],
                    "peaks_vs_2592": [
                        peak_value((u - ref)[:, :, i], t) for i in range(4)
                    ],
                }
            )
        output[name] = {"cases": cases}
        if len(data) == 2:
            peaks = [peak_value((data[0] - data[1])[:, :, i], t) for i in range(4)]
            output[name]["paired_peaks"] = peaks
            assert all(
                p["upper_nm"] >= gap * 1e6 - 1e-6
                for p, gap in zip(
                    peaks, record["surface"]["max_node_gap_mm"], strict=True
                )
            )
            print(
                name,
                [p["upper_nm"] for p in peaks],
                [c["peaks_vs_2592"][-1]["upper_nm"] for c in cases],
                flush=True,
            )
    return output


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    root = Path(sys.argv[1])
    output = compare(root)
    (root / "seam.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
