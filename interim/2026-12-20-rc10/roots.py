"""Solve at one prescribed load from both rising and falling segments."""

import argparse
import hashlib
import json
import tempfile

from arc import HERE, F, Path, Solver, np, require, start, trial, write

# isort: split
from midpoint_paths import MESH, controls

# isort: split
from turn import State

GOAL = 0.9855642


def solve(work):
    m = Solver()
    base = start(m, work / "deep.npz", 122)
    with np.load(work / "responses.npz") as z:
        p = z["load"]
        v = z["du"]
        ticks = z["ticks"]
    roots = []
    for i in range(1, len(p)):
        if (p[i - 1] - GOAL) * (p[i] - GOAL) >= 0:
            continue
        alpha = (GOAL - p[i - 1]) / (p[i] - p[i - 1])
        seed = v[i - 1] * (1 - alpha) + v[i] * alpha
        point = trial(m, base, GOAL, seed, 20)
        if point is None:
            continue
        delta = point.hist[-1] - base.hist[-1]
        val = m.load @ delta
        print("found", ticks[i], val, point.rows[-1], flush=True)
        if all(abs(val - other) > 1e-8 for other, _, _ in roots):
            roots.append((val, ticks[i], delta))
    require(len(roots) >= 2, "did not reproduce multiple equilibria")
    with (work / "roots.npz").open("xb") as fp:
        np.savez_compressed(
            fp, du=[z[-1] for z in roots], ticks=[z[1] for z in roots], p=GOAL
        )


def check(work, exe):
    m = Solver()
    base = start(m, work / "deep.npz", 122)
    old = json.loads((HERE.parent / "2026-12-20-rc9/bisection.json").read_bytes())
    guide = json.loads((HERE / "turning.json").read_bytes())
    require(
        hashlib.sha256((work / "deep.npz").read_bytes()).hexdigest()
        == guide["sha256"]["deep"]
        == old["paths"]["deep"]["sha256"],
        "wrong starting point",
    )
    grid = {z["tick"] // 32: z for z in guide["rows"] if z["tick"] % 32 == 0}
    with np.load(work / "roots.npz") as z:
        du, ticks, p = z["du"], z["ticks"], float(z["p"])
    require(
        du.shape == (len(ticks), len(m.load))
        and len(ticks) >= 2
        and np.isfinite(du).all()
        and p == GOAL,
        "missing roots",
    )
    rows = []
    fields = []
    for t, d in zip(ticks, du, strict=True):
        t = int(t)
        u = base.hist[-1] + d
        delta = u - base.hist[-1]
        value = float(m.load @ delta)
        require(
            grid[t - 1]["work"] < value < grid[t]["work"]
            and (grid[t - 1]["load"] - p) * (grid[t]["load"] - p) < 0,
            "outside bracket",
        )
        gap, _, stress, _, plastic, strain = m.evaluate(delta, base.stress, p, F, False)
        require(0 <= gap < 1e-9, "unbalanced")
        state = State(
            base.rows + [[p, gap, plastic, strain, 0]], base.hist + [u], stress
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "alternate.npz"
            write(m, state, path)
            item, _ = controls.inspect(path, exe, 135, 32, MESH, ordered=True)
        require(item["history"][:-1] == old["paths"]["deep"]["history"][:122], "prefix")
        fields.append(m.full(delta))
        rows.append(
            {
                "tick": t,
                "work": value,
                "delta_mm": float(np.linalg.norm(fields[-1], axis=1).max() * 1000),
                "strain": float(strain),
                "plastic": int(plastic),
                "residual": float(gap),
                "rust": item["rust"],
            }
        )
    distances = [
        [float(np.linalg.norm(a - b, axis=1).max() * 1000) for b in fields]
        for a in fields
    ]
    require(
        min(distances[i][j] for i in range(len(rows)) for j in range(i)) > 1e-4,
        "duplicate",
    )
    return {
        "sha256": hashlib.sha256((work / "roots.npz").read_bytes()).hexdigest(),
        "load": p,
        "rows": rows,
        "distance_mm": distances,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--solve", action="store_true")
    args = cli.parse_args()
    if args.solve:
        solve(args.work)
    data = check(args.work, args.exe)
    out = HERE / "roots.json"
    if args.solve:
        with out.open("x", newline="\n") as fp:
            json.dump(data, fp, indent=2, allow_nan=False)
            fp.write("\n")
    else:
        require(data == json.loads(out.read_bytes()), "different equilibria")
    print(len(data["rows"]), max(map(max, data["distance_mm"])))
