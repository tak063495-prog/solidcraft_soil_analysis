"""Replay every committed state of the fixed-strength studies with Python and Rust."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "2026-12-20-rc4"
sys.path.insert(0, str(PREVIOUS))
from boundary import MESH, controls, difference, matched, targets


def require(ok):
    if not ok:
        raise ValueError("incompatible fixed-strength study")


def response(limit):
    """Validate the response samples. They are not a load history."""
    data = json.loads((HERE / "curve67.json").read_bytes())
    require(
        data["source"] == limit["sha256"]
        and data["keep"] == len(limit["history"]) - 1 == 67
        and data["site"] == 18716
        and data["start"] == limit["history"][-2][0]
        and data["best"] == limit["rust"]["progress"]
        and len(data["curves"]) == 2
    )
    trials = 0
    for sign, rows, name, size in zip(
        (-1, 1), data["curves"], ("insertlo", "inserthi"), (22, 32), strict=True
    ):
        require(len(rows) == size)
        old = 0
        for margin, p, err in rows:
            require(
                0 <= err < 1e-9
                and data["start"] < p < data["best"]
                and sign * margin > old
            )
            old = sign * margin
        file = json.loads((HERE / (name + ".json")).read_bytes())
        require(file["best"] == data["best"] and file["sign"] == sign)
        seen = set()
        for idx, a, p, seed, ok in file["attempts"]:
            require(
                0 <= idx < len(rows)
                and abs(rows[idx][0] - a) < 1e-6
                and abs(rows[idx][1] - p) < 1e-9
                and seed in (0, 1)
                and ok is False
                and (idx, seed) not in seen
            )
            seen.add((idx, seed))
        require({(i, j) for i, _ in seen for j in (0, 1)} == seen)
        trials += len(seen)
    require(trials == 30)
    return {
        "source": data["source"],
        "samples": sum(map(len, data["curves"])),
        "attempts": trials,
    }


def compare_common(work, paths, changes, *, parents=None):
    """Compare the actual 661-point fields only at shared gravity knots."""
    model = controls.plane.Plane(4, 2)
    samples = {}

    def fields(name):
        if name not in samples:
            record = paths[name]
            path = work / (name + ".npz")
            require(hashlib.sha256(path.read_bytes()).hexdigest() == record["sha256"])
            with np.load(path, allow_pickle=False) as raw:
                samples[name] = {
                    q: model.full(u)[model.ids]
                    for (q, *_), u in zip(record["history"], raw["u"], strict=True)
                }
        return samples[name]

    results = {}
    for child, final in changes.items():
        parent = (parents or {"quarterB": "halfB", "halfB": "alt134"}).get(
            child, "grid134"
        )
        a, b = fields(parent), fields(child)
        rows = [{"load": t, **difference(x, b[t])} for t, x in a.items() if t in b]
        require(rows and (rows[-1]["load"] == 1.0) == (final is not None))
        if final is not None:
            require(rows[-1] == {"load": 1.0, **final})
        results[child] = {"parent": parent, "rows": rows}
    return results


def check(work, exe):
    older = json.loads((PREVIOUS / "boundary.json").read_bytes())["paths"]
    guide = json.loads((HERE.parent / "2026-12-17-rc3" / "gravity.json").read_bytes())[
        "paths"
    ]["cross124s16k0"]
    diagnostics = response(older["limit135"])
    paths = {}
    comparisons = {}

    def read(name, factor, n):
        record, vec = controls.inspect(work / (name + ".npz"), exe, factor, n, MESH)
        paths[name] = record
        return record, vec

    for key in ("grid134", "alt134"):
        pair = read(key, 134, 32)
        require(pair[0] == older[key])
        targets(guide, pair[0])
        if key == "grid134":
            for trial, keep in (("thirds", 168), ("guidedA", 168), ("biasedA", 169)):
                fine = read(trial, 134, 64)
                require(fine[0]["history"][:keep] == older["fine134"]["history"][:keep])
                comparisons[trial] = matched(pair, fine)
        else:
            fine = read("halfB", 134, 64)
            require(fine[0]["history"][:121] == older["fine134"]["history"][:121])
            comparisons["halfB"] = matched(pair, fine)
    for name, keep in (("coarse39", 39), ("guided135", 64)):
        record = read(name, 135, 16)[0]
        require(record["history"][:keep] == older["limit135"]["history"][:keep])
    targets(guide, read("grid1345", 134.5, 32)[0])
    targets(paths["alt134"], read("fromB", 135, 64)[0])
    comparisons["quarterB"] = matched(fine, read("quarterB", 134, 128))
    return {
        "mesh": MESH,
        "source": guide["sha256"],
        "paths": paths,
        "comparisons": comparisons,
        "response": diagnostics,
        "common": compare_common(work, paths, comparisons),
    }


def check_restarts(work, exe, guide):
    """Recheck the additional F=1.35 attempts made after the UI study."""
    limit = json.loads((PREVIOUS / "boundary.json").read_bytes())["paths"]["limit135"]
    paths = {}
    for keep, bias, cut in ((57, 0, 4), (61, 0.1, 3), (67, 0, 2)):
        key = f"end{keep}"
        case, _ = controls.inspect(work / (key + ".npz"), exe, 135, 16, MESH)
        require(case["history"][:keep] == limit["history"][:keep])
        paths[key] = {"keep": keep, "bias": bias, "cut": cut, "budget": 780, **case}
    report = {
        "source": limit["sha256"],
        "guide": guide["sha256"],
        "mesh": MESH,
        "paths": paths,
    }
    require(report == json.loads((HERE / "restarts.json").read_bytes()))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    result = check(opt.work, opt.exe)
    print(result["comparisons"])
    if opt.out:
        with opt.out.open("x", encoding="utf8", newline="\n") as fp:
            json.dump(result, fp, indent=2, allow_nan=False)
            fp.write("\n")
    elif json.loads((HERE / "studies.json").read_bytes()) != result:
        raise ValueError("different study")
    else:
        check_restarts(opt.work, opt.exe, result["paths"]["grid1345"])
