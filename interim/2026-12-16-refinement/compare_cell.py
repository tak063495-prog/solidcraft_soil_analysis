"""Full-volume and continuous lower seam comparisons for nonmatching Tet10 grids."""

import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import graded  # noqa: F401
import numpy as np

# isort: split
import overlay
import peak
import seam


def face_peak(gap, scale, xyz, region):
    faces = xyz[:, :, 2] == 0.5
    indices = np.where((region == 1) & (faces.sum(axis=1) == 3))[0]
    area = 0.0
    best = None
    lookup = {tuple(sorted(pair)): i for i, pair in enumerate(peak.PAIRS)}
    for i in indices:
        v = np.where(faces[i])[0]
        edge = [
            lookup[tuple(sorted((j, k)))]
            for j, k in zip(v, np.roll(v, -1), strict=True)
        ]
        row = gap[i, [*v, *edge], 2]
        x = xyz[i, v, :2]
        area += abs(np.linalg.det(x[1:] - x[0])) / 2
        q, r, s = max(seam.candidates([Fraction(int(a), int(scale)) for a in row]))
        if best is None or q > best:
            best = q
            pos = x[0] + float(r) * (x[1] - x[0]) + float(s) * (x[2] - x[0])
    if abs(area - 1.0) > 1e-12 or best is None:
        raise ValueError("incomplete lower face")
    return {
        "lower_nm": math.floor(best * 10**9),
        "upper_nm": math.ceil(best * 10**9),
        "xy_m": pos.tolist(),
        "triangles": len(indices),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    a, b, out = map(Path, sys.argv[1:])
    report = overlay.compare(a, b, trace=face_peak)
    out.write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
