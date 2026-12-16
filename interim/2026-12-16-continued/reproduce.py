"""Recompute the original Tri6 path, including the committed load schedule."""

import argparse
import itertools
import json
from pathlib import Path

from frozen import replay
from original_tri6 import HERE, model, require
from prefix import run as start
from search import F, State, probe, trial, write
from verify_tri6 import check, save


def schedule(path):
    data = json.loads(path.read_bytes())
    rows = data["history"]
    prefix = json.loads((HERE / "prefix.json").read_bytes())
    require(
        len(rows) > len(prefix) == 60 and [r[0] for r in rows[:60]] == prefix,
        "changed load prefix",
    )
    require(
        data["mode"] == "fixed"
        and data["diagonal"] == "original"
        and data["points_per_element"] == 3
        and data["elements"] == 6400
        and not data["midpoints"],
        "wrong model",
    )
    require(
        all(r[1] == 1.35 for r in rows)
        and all(a[0] < b[0] <= 1.0 for a, b in itertools.pairwise(rows)),
        "invalid load controls",
    )
    require(data["rust"]["progress"] == rows[-1][0], "different endpoint")
    return [(r[0], 4 if k == 60 else 1) for k, r in enumerate(rows) if k >= 60]


def adjust(m, state, seed, plan, loads):
    """Re-solve from the shared prefix using only displacement predictors from seed."""
    for goal, _ in plan:
        i = len(state.hist)
        h = seed.rows[i][0] - seed.rows[i - 1][0]
        v = (seed.hist[i] - seed.hist[i - 1]) * ((goal - state.load) / h)
        state = probe(m, state, goal, v)
        require(state is not None, "failed intermediate correction")
    goal = loads[0]
    require(seed.load > state.load, "predictor must exceed the previous accepted load")
    v = (seed.hist[-1] - state.hist[-1]) * (
        (goal - state.load) / (seed.load - state.load)
    )
    return replay(m, state, loads, seed=v)


def extend(m, state, plan):
    for target, span in plan:
        result = trial(m, state, target, span, 40)
        require(result is not None, "failed increment")
        state = result
        print("retained", len(state.hist), target, span, m.iterations, flush=True)
    return state


def reproduce_path(m, prefix, plan, meta):
    rows, hist, _, stress = m.prefix(prefix, 60, F)
    base = State(rows, hist, stress)
    m.iterations = 0
    recipe = meta.get("trials", [])
    if not recipe:
        return extend(m, base, plan)
    require(recipe[-1] == plan[-1][0], "wrong final trial")
    aux = meta.get("predictor")
    if aux is None:
        return replay(m, extend(m, base, plan[:-1]), recipe)
    k = aux["shared"]
    require(
        60 <= k < 60 + len(plan) - 1
        and len(aux["intermediate"]) == 60 + len(plan) - k - 1,
        "different predictor count",
    )
    base = extend(m, base, plan[: k - 60])
    # Only displacement predictors from this temporary path may enter the committed one.
    temp = extend(m, base, [(t, 1) for t in aux["intermediate"]])
    seed = replay(m, temp, aux["trials"])
    return adjust(m, base, seed, plan[k - 60 : -1], recipe)


def solve(folder, exe, prefix=None, source=HERE / "slope.json"):
    plan = schedule(source)
    folder.mkdir()
    if prefix is None:
        prefix = folder / "prefix.npz"
        start(prefix)
    m = model("2")
    meta = json.loads(source.read_bytes())
    state = reproduce_path(m, prefix, plan, meta)
    out = folder / "original.npz"
    write(m, state, out)
    info = check(out, exe, prefix, prefix=60)
    require(info["mesh"] == meta["mesh"], "different mesh")
    require(
        [r[0] for r in info["history"]] == [r[0] for r in meta["history"]],
        "different accepted loads",
    )
    for key in ("trials", "predictor"):
        if key in meta:
            info[key] = meta[key]
    save(out, folder / "slope", info)
    print("last gravity", state.load)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("exe", type=Path)
    p.add_argument("--prefix", type=Path)
    p.add_argument("--source", type=Path, default=HERE / "slope.json")
    args = p.parse_args()
    solve(args.folder, args.exe, args.prefix, args.source)
