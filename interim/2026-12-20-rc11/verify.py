"""Replay a fixed-history response on both sides of each discrete solution."""

import argparse
import hashlib
import json
import tempfile

from perturb import HERE, F, Path, np, require, source, tangent

# isort: split
from arc import write

# isort: split
from midpoint_paths import MESH, controls
from turn import State


def rust(m, state, exe):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "check.npz"
        write(m, state, path)
        item, _ = controls.inspect(path, exe, 135, 32, MESH, ordered=True)
    old = json.loads((HERE.parent / "2026-12-20-rc9/bisection.json").read_bytes())
    require(
        item["history"][:122] == old["paths"]["deep"]["history"][:122], "changed prefix"
    )
    return item["rust"]


def measure(m, base, d, value):
    u = base.hist[-1] + d
    v = u - base.hist[-1]
    gap, _, stress, _, plastic, strain = m.evaluate(v, base.stress, value, F, False)
    require(0 <= gap < 1e-9, "unbalanced")
    state = State(
        base.rows + [[value, gap, plastic, strain, 0]], base.hist + [u], stress
    )
    return (
        state,
        v,
        {
            "load": float(value),
            "work": float(m.load @ v),
            "residual": float(gap),
            "delta_mm": float(np.linalg.norm(m.full(v), axis=1).max() * 1000),
            "plastic": int(plastic),
            "strain": float(strain),
        },
    )


def verify(work, exe):
    m, base, p, seeds = source(work)
    with np.load(work / "perturbed.npz") as z:
        items = {
            tuple(k): (float(v), d)
            for k, v, d in zip(z["keys"], z["loads"], z["du"], strict=True)
        }
        require(len(items) == len(z["keys"]), "duplicate key")
    rows = []
    offsets = (0, -9, 9, -8, 8, -7, 7)
    fields = {k: [] for k in offsets}
    for i, seed in enumerate(seeds):
        points = []
        for k in offsets:
            value, d = items[i, k]
            require(
                value == p + (0 if k == 0 else (1 if k > 0 else -1) * 10.0 ** -abs(k)),
                "changed load",
            )
            state, v, point = measure(m, base, d, value)
            if k == 0:
                require(np.linalg.norm(v - seed) < 1e-6, "wrong center")
                dv = tangent(m, base, p, v)
                slope = float(m.load @ dv)
            else:
                err = float(
                    np.linalg.norm((v - items[i, 0][1]) / (value - p) - dv)
                    / np.linalg.norm(dv)
                )
                require(err < 0.04, "left local neighborhood")
                point["relative_error"] = err
            if abs(k) == 7:
                point["rust"] = rust(m, state, exe)
            points.append(dict(offset=k, **point))
            fields[k].append(m.full(v))
        secants = []
        for lo, hi in zip(points[1::2], points[2::2], strict=True):
            s = (hi["work"] - lo["work"]) / (hi["load"] - lo["load"])
            require(abs(s / slope - 1) < 0.04, "secant does not match tangent")
            secants.append(s)
        rows.append(
            {"root": i + 1, "tangent": slope, "secants": secants, "points": points}
        )
        print(i + 1, slope, secants, flush=True)
    dist = [
        float(
            min(
                np.linalg.norm(a - b, axis=1).max() * 1000
                for i, a in enumerate(group)
                for b in group[:i]
            )
        )
        for group in fields.values()
    ]
    require(min(dist) > 1e-4, "duplicate fields")
    return {
        "sha256": {
            k: hashlib.sha256((work / (k + ".npz")).read_bytes()).hexdigest()
            for k in ("deep", "roots", "perturbed")
        },
        "load": p,
        "rows": rows,
        "min_distance_mm": dist,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    doc = verify(args.work, args.exe)
    if args.out:
        with args.out.open("x", newline="\n") as f:
            json.dump(doc, f, indent=2, allow_nan=False)
            f.write("\n")
    else:
        require(
            doc == json.loads((HERE / "response.json").read_bytes()), "changed response"
        )
