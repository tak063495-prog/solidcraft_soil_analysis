"""Compare local material partitions while keeping every displacement fixed."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from branch import HERE, F, Solver, read, require

# isort: split
sys.path.insert(0, str(HERE.parent / "2026-12-16-accuracy"))
from substep import update


def local(m, file):
    q, h, f = read(m, file)
    require(f == F and np.all(np.diff(q) > 0), "wrong path")
    old = np.zeros((len(m.w), 4))
    rows = []
    for i, p in enumerate(q[1:], 1):
        du = h[i] - h[i - 1]
        strain = (m.B @ du).reshape(-1, 3)
        samples = []
        for n in (1, 2, 4, 8):
            stress, _, _ = update(old, strain, F, n, tangent=False)
            force = m.BT @ (m.w * stress[:, :3]).ravel() - p * m.load
            gap = float(np.linalg.norm(force) / m.norm)
            require(np.isfinite(gap), "wrong residual")
            if n == 1:
                require(gap < 1e-9, "unbalanced archived step")
                reference = stress
            diff = abs(stress - reference)
            peak = int(np.argmax(diff) // 4)
            samples.append([gap, float(diff.max()), peak])
        half = update(old, strain / 2, F, 1, tangent=False)[0]
        residual = m.BT @ (m.w * half[:, :3]).ravel() - (p + q[i - 1]) * m.load / 2
        mid = float(np.linalg.norm(residual) / m.norm)
        old = reference
        rows.append({"step": i, "load": float(p), "mid": mid, "samples": samples})
    return rows


def run(work, key):
    file = work / f"{key}.npz"
    guide = json.loads((HERE.parent / "2026-12-20-rc10/turning.json").read_bytes())
    digest = hashlib.sha256(file.read_bytes()).hexdigest()
    require(digest == guide["sha256"][key], "wrong path")
    m = Solver()
    rows = local(m, file)
    for i in range(4):
        t = max(rows, key=lambda r: r["samples"][i][0])
        print(key, i, t["step"], t["samples"][i], flush=True)
    print("mid", max((t["mid"], t["step"]) for t in rows), flush=True)
    return {"source": digest, "key": key, "rows": rows}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("key", choices=("baseA", "deep"))
    args = p.parse_args()
    result = run(args.work, args.key)
    with (args.work / f"drift-{args.key}.json").open("x", newline="\n") as fp:
        json.dump(result, fp, allow_nan=False, indent=2)
        fp.write("\n")
