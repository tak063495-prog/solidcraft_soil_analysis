"""Compare all Cartesian force components against clipped-face Duffy integration."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path.cwd()
sys.path.insert(0, str(ROOT / "tools"))
import fem_reference as fem
from hydrostatic_cut_volume_reference import force


def cases():
    rng = np.random.default_rng(1212)
    for _ in range(48):
        while True:
            p = rng.uniform(-1, 1, (4, 3))
            if np.linalg.det(p[1:] - p[0]) > 0.25:
                break
        heights = sorted(p[:, 2])
        for z1, z2 in zip(heights[:3], heights[1:], strict=True):
            h = (z1 + z2) / 2
            for quadratic in [False, True]:
                points = p.tolist()
                mesh = {"nodes": points, "tetrahedra": [list(range(4))]}
                if quadratic:
                    points.extend(((p[i] + p[j]) * .5).tolist() for i, j in fem.EDGES)
                    mesh["tetrahedra10"] = [list(range(10))]
                yield ({"points": points, "level": h, "gamma": 9.81},
                       force(mesh, 0, h, 9.81, check_order=4)["force"])


def audit(probe):
    requests, expected = zip(*cases())
    with tempfile.TemporaryDirectory() as directory:
        source, dest = [Path(directory) / s for s in ["input.json", "output.json"]]
        source.write_text(json.dumps(requests), encoding="utf-8")
        subprocess.run([probe, source, dest], check=True)
        values = json.loads(dest.read_text(encoding="utf-8"))
    diffs = [np.linalg.norm(actual - ref) / np.linalg.norm(ref)
             for actual, ref in zip(values, expected, strict=True)]
    print(json.dumps({"cases": len(diffs), "max_relative_l2": max(diffs),
                      "median_relative_l2": float(np.median(diffs))}, allow_nan=False))
    if not np.all(np.array(diffs) < 1e-10):
        raise ValueError("force discrepancy")


if __name__ == "__main__":
    audit(sys.argv[1])
