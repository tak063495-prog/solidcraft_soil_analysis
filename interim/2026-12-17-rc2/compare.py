"""Audit every accepted state and compare matched F values without interpolating solutions."""

import argparse
import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-17-rc"))
from paths import MESH, audit, controls
from refine import grid

require = controls.require


def difference(x, y):
    require(
        x.shape == y.shape == (661, 2)
        and np.isfinite(x).all()
        and np.isfinite(y).all(),
        "invalid sample",
    )
    length = np.linalg.norm(y)
    require(length > 0, "zero reference")
    local = np.linalg.norm(x - y, axis=1)
    return {
        "relative": float(np.linalg.norm(x - y) / length),
        "max_mm": float(local.max() * 1000),
        "peak_point": int(local.argmax()),
    }


def compare(knots, fields):
    # Use the intersection with the original knots. A stopped trajectory
    # can be compared through its last shared knot, never at the requested F.
    out = []
    for left, right in itertools.pairwise(fields):
        a, b = left["samples"], right["samples"]
        shared = [f for f in knots[1:] if f in a and f in b]
        require(shared, "no common reduction")
        out.append(
            {
                "paths": [left["name"], right["name"]],
                "rows": [{"F": float(f), **difference(a[f], b[f])} for f in shared],
            }
        )
    return out


def require_grid(knots, f, divisions):
    require(
        f[0] == 1 and 1 < f[-1] <= knots[-1] and np.all(np.diff(f) > 0),
        "invalid reduction",
    )
    expected = (
        knots
        if divisions == 1
        else np.array([1.0] + [v for _, v in grid(knots, divisions)])
    )
    require(np.isin(expected[expected <= f[-1]], f).all(), "missing subdivision")
    require(
        np.diff(f).max() <= np.diff(knots).max() / divisions + 5e-16,
        "excessive increment",
    )


def run(folder, exe, names, partial, controls_fixed):
    model = controls.plane.Plane(4, 2)
    paths = {}
    levels = []
    variant = {}
    prefix = None
    base_record = json.loads(
        (HERE.parent / "2026-12-17-rc" / "fixed.json").read_bytes()
    )["staged"]["reductions40"]
    for name, divisions in [("reductions40", 1), *names, *partial]:
        src = folder / (name + ".npz")
        record = audit(src, exe)
        require(
            record["mode"] == "reduction"
            and record["max_load_step"] <= 1 / 32
            and name not in paths,
            "invalid path",
        )
        with np.load(src, allow_pickle=False) as a:
            require(
                controls.signature(a) == MESH and a["stress"].shape == (19200, 4),
                "wrong geometry",
            )
            r, u = a["progress"], a["u"]
        n = int(np.count_nonzero(r[:, 5] == 1))
        f = r[n - 1 :, 5]
        if prefix is None:
            require(record == base_record, "different baseline")
            prefix = (r[:n], u[:n])
            knots = f.copy()
        else:
            np.testing.assert_array_equal(prefix[0], r[:n])
            np.testing.assert_array_equal(prefix[1], u[:n])
        require_grid(knots, f, divisions)
        selected = (name, divisions) not in partial
        if selected or name in ("fourD", "fourE"):
            fields = {
                v: model.full(x)[model.ids]
                for v, x in zip(f, u[n - 1 :], strict=True)
                if v in knots
            }
            if selected:
                levels.append({"name": name, "samples": fields})
            if name in ("fourD", "fourE"):
                require(divisions == 4 and f[-1] == 1.3, "missing equal-count endpoint")
                variant[name] = fields[1.3]
        paths[name] = {
            **record,
            "divisions": divisions,
            "steps": len(f) - 1,
            "max_delta": float(np.diff(f).max()),
            "selected": selected,
        }
        print(name, divisions, len(r), f[-1], record["rust"], flush=True)
    pairs = compare(knots, levels)
    for pair in pairs:
        print(pair["paths"], pair["rows"][-1], flush=True)
    require(
        paths["fourD"]["steps"] == paths["fourE"]["steps"], "different increment counts"
    )
    fixed = {}
    for name, strength, steps in controls_fixed:
        rec, _ = controls.inspect(folder / (name + ".npz"), exe, strength, steps, MESH)
        fixed[name] = rec
    return {
        "mesh": MESH,
        "gravity": len(prefix[0]),
        "paths": paths,
        "comparisons": pairs,
        "fixed": fixed,
        "same_count": difference(variant["fourD"], variant["fourE"]),
    }


def label(s):
    key, num = s.split(":")
    return key, int(num)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("--save", type=Path)
    cli.add_argument("--levels", nargs="+", type=label)
    cli.add_argument("--partial", nargs="+", type=label, default=[])
    cli.add_argument("--fixed", nargs="+", default=[])
    opt = cli.parse_args()
    if opt.save:
        require(opt.levels, "missing comparison")
        levels, partial = opt.levels, opt.partial
        fixed = [(s.split(":")[0], *map(int, s.split(":")[1:])) for s in opt.fixed]
    else:
        expected = json.loads((HERE / "nested.json").read_bytes())
        levels, partial = [], []
        for name, row in expected["paths"].items():
            if name != "reductions40":
                (levels if row["selected"] else partial).append(
                    (name, row["divisions"])
                )
        fixed = [
            (name, round(row["factor"] * 100), row["steps"])
            for name, row in expected["fixed"].items()
        ]
    result = run(opt.folder, opt.exe, levels, partial, fixed)
    if opt.save:
        with opt.save.open("x", encoding="utf8", newline="\n") as f:
            json.dump(result, f, allow_nan=False, indent=2)
            f.write("\n")
    else:
        require(expected == result, "changed replay")
