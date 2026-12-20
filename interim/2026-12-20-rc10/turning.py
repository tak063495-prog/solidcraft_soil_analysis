"""Replay fixed-history work-controlled samples. Never chain decreasing loads."""

import argparse
import hashlib
import json
import tempfile

from arc import HERE, F, Path, Solver, np, read, require, start, write

# isort: split
from turn import State

# isort: split
from midpoint_paths import MESH, controls


def check(work, exe):
    old = json.loads((HERE.parent / "2026-12-20-rc9/bisection.json").read_bytes())
    hashes = {}
    for name in ("baseA", "deep", "responses", "fine"):
        hashes[name] = hashlib.sha256((work / (name + ".npz")).read_bytes()).hexdigest()
        if name in old["paths"]:
            require(hashes[name] == old["paths"][name]["sha256"], "different history")
    m = Solver()
    q, _, f = read(m, work / "baseA.npz")
    base = start(m, work / "deep.npz", 122)
    require(
        f == F and old["mesh"] == MESH and q[55] > base.load == (q[54] + q[55]) / 2,
        "prefix",
    )
    ref = float(m.load @ base.predictor(q[55], 1))
    require(ref > 0, "reference")
    cases = {}
    for source, sub in (("responses", 32), ("fine", 1)):
        with np.load(work / (source + ".npz")) as z:
            for tick, p, du in zip(z["ticks"], z["load"], z["du"], strict=True):
                t = int(tick) * sub
                require(
                    t not in cases
                    and t > 0
                    and tick == int(tick)
                    and base.load < p <= q[55],
                    "load",
                )
                require(
                    du.shape == m.load.shape and np.isfinite(du).all(), "displacement"
                )
                cases[t] = float(p), du
    peak = max(cases, key=lambda t: cases[t][0])
    require(
        peak - 1 in cases
        and peak + 1 in cases
        and all(
            cases[t][0] < cases[peak][0]
            for t in (peak - 1, peak + 1, min(cases), max(cases))
        ),
        "peak",
    )
    rows = []
    results = {}
    for t, (p, du) in sorted(cases.items()):
        u = base.hist[-1] + du
        delta = u - base.hist[-1]
        gap, _, stress, _, plastic, strain = m.evaluate(delta, base.stress, p, F, False)
        work_value = float(m.load @ delta)
        require(
            0 <= gap < 1.0e-9 and abs(work_value / ref - t / 1024) < 1e-9,
            "unbalanced trial",
        )
        mm = float(1000 * np.linalg.norm(m.full(delta), axis=1).max())
        rows.append(
            {
                "tick": t,
                "work": work_value,
                "load": p,
                "delta_mm": mm,
                "residual": float(gap),
                "strain": float(strain),
                "plastic": int(plastic),
            }
        )
        if t in {min(cases), peak, max(cases)}:
            state = State(
                base.rows + [[p, gap, plastic, strain, 0]], base.hist + [u], stress
            )
            with tempfile.TemporaryDirectory() as folder:
                path = Path(folder) / "candidate.npz"
                write(m, state, path)
                item, _ = controls.inspect(path, exe, 135, 32, MESH, ordered=True)
            require(
                item["history"][:-1] == old["paths"]["deep"]["history"][:122], "history"
            )
            results[str(t)] = item["rust"]
    return {
        "mesh": MESH,
        "sha256": hashes,
        "factor": F,
        "prefix": 122,
        "start": base.load,
        "target": float(q[55]),
        "unit_work": ref,
        "peak": peak,
        "rows": rows,
        "rust": results,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    data = check(args.work, args.exe)
    if args.out:
        with args.out.open("x", newline="\n") as fp:
            json.dump(data, fp, indent=2, allow_nan=False)
            fp.write("\n")
    else:
        require(
            data == json.loads((HERE / "turning.json").read_bytes()), "changed response"
        )
    print(
        "verified",
        len(data["rows"]),
        data["peak"],
        max(r["load"] for r in data["rows"]),
    )
