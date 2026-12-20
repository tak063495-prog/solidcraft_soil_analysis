"""Compare local midpoint insertions at unchanged strength on the original mesh."""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "2026-12-20-rc6"
sys.path.insert(0, str(PREVIOUS))
from refinements import MESH, compare_common, controls, difference, matched, require


def insertion(parent, child):
    """Validate all original loads, the midpoint, and the saved prefix."""
    p, q = parent["history"], child["history"]
    require(len(q) == len(p) + 1 and p[-1][0] == q[-1][0] == 1.0)
    k = next((i for i, a in enumerate(p) if a[0] != q[i][0]), 0)
    require(0 < k < len(p) and p[:k] == q[:k])
    require([x[0] for x in p[k:]] == [x[0] for x in q[k + 1 :]])
    require(p[k - 1][0] < q[k][0] < p[k][0] and (p[k - 1][0] + p[k][0]) / 2 == q[k][0])
    return [p[k - 1][0], q[k][0], p[k][0]]


def check(work, exe):
    old = json.loads((PREVIOUS / "paths.json").read_bytes())["paths"]
    paths = {}
    fields = {}
    changes = {}
    parents = {}
    series = {}
    limits = {}

    def read(key, n=16):
        item, vec = controls.inspect(work / (key + ".npz"), exe, 135, n, MESH)
        print(key, item["rust"]["progress"], flush=True)
        paths[key] = item
        fields[key] = vec
        return item

    for label, source, end in [("A", "guards62", 84), ("B", "joint62", 75)]:
        parent = anchor = "base" + label
        ref = read(anchor)
        require(ref == old[source])
        series[label] = [anchor]
        stop = read("last" + label)
        require(stop["history"][:-1] == ref["history"][:-1])
        require(stop["rust"]["progress"] == (1 + ref["history"][-2][0]) / 2 < 1)
        for k in range(69, end + 1):
            key = label + str(k)
            child = read(key)
            span = insertion(paths[parent], child)
            limits[key] = {
                "span": span,
                "base": difference(fields[anchor], fields[key]),
            }
            parents[key] = parent
            changes[key] = difference(fields[parent], fields[key])
            series[label].append(key)
            parent = key
    first = read("halfGuard", 32)
    require(first == old["halfGuard"])
    redo = read("halfRedo", 32)
    require(redo["history"][:117] == first["history"][:117])
    require(first["rust"]["progress"] < redo["rust"]["progress"] < 1)
    require(
        matched((paths["baseA"], fields["baseA"]), (redo, fields["halfRedo"])) is None
    )
    shared = compare_common(work, paths, changes, parents=parents)
    for key, value in changes.items():
        rows = shared[key]["rows"]
        require(len(rows) == len(paths[parents[key]]["history"]))
        limits[key].update(
            parent=parents[key],
            final=value,
            shared=len(rows),
            peak=max(rows, key=lambda x: x["relative"]),
        )
        print(key, limits[key], flush=True)
    return {
        "mesh": MESH,
        "series": series,
        "paths": paths,
        "changes": limits,
        "cross": difference(fields[series["A"][-1]], fields[series["B"][-1]]),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--out", type=Path)
    cli.add_argument(
        "--ordered",
        action="store_true",
        help="repeat with tighter principal stress order checks",
    )
    opt = cli.parse_args()
    data = check(opt.work, opt.exe)
    if opt.out:
        with opt.out.open("x", newline="\n") as fp:
            json.dump(data, fp, allow_nan=False, indent=2)
            fp.write("\n")
    else:
        require(data == json.loads((HERE / "local.json").read_bytes()))
    print(data["cross"])
    if opt.ordered:
        for key, item in data["paths"].items():
            again, _ = controls.inspect(
                opt.work / (key + ".npz"),
                opt.exe,
                135,
                item["steps"],
                MESH,
                ordered=True,
            )
            require(
                again["history"] == item["history"]
                and again["sha256"] == item["sha256"]
            )
            print("verified order", key, flush=True)
