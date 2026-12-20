"""Consistency checks for late local subdivision and contact diagnostics."""

import math
from itertools import pairwise


def require(ok):
    if not ok:
        raise ValueError("inconsistent refinement evidence")


def local(data, baseline, history):
    paths = data["paths"]
    series = data["series"]
    require(data["mesh"] == baseline["mesh"] and set(series) == {"A", "B"})
    changes = data["changes"]
    require(
        set(paths)
        == {"halfGuard", "halfRedo", "lastA", "lastB"}
        | {s for v in series.values() for s in v}
    )
    require(set(changes) == {s for v in series.values() for s in v[1:]})

    def check_difference(item):
        require(
            0 <= item["peak_point"] < 661
            and all(
                math.isfinite(item[k]) and item[k] >= 0 for k in ("relative", "max_mm")
            )
        )

    check_difference(data["cross"])
    for key, case in paths.items():
        require(
            case["factor"] == 1.35
            and case["steps"] == (32 if key.startswith("half") else 16)
        )
        require(history(case) == (key in changes or key.startswith("base")))
    for label, old in (("A", "guards62"), ("B", "joint62")):
        names = series[label]
        base = "base" + label
        require(
            names[0] == base
            and paths[base] == baseline["paths"][old]
            and len(names) > 1
        )
        root = paths[base]["history"]
        failed = paths["last" + label]["history"]
        require(failed[:-1] == root[:-1] and failed[-1][0] == (1 + root[-2][0]) / 2)
        for parent, name in pairwise(names):
            diff = changes[name]
            p, q = (paths[s]["history"] for s in (parent, name))
            require(
                len(q) == len(p) + 1
                and diff["parent"] == parent
                and diff["shared"] == len(p)
            )
            i = next((i for i, x in enumerate(p) if x[0] != q[i][0]), 0)
            require(
                i > 0
                and p[:i] == q[:i]
                and [x[0] for x in p[i:]] == [x[0] for x in q[i + 1 :]]
            )
            a, m, b = diff["span"]
            require([a, m, b] == [p[i - 1][0], q[i][0], p[i][0]] and m == (a + b) / 2)
            for k in ("final", "base", "peak"):
                check_difference(diff[k])
            require(
                diff["peak"]["load"] in {x[0] for x in p}
                and diff["peak"]["relative"] >= diff["final"]["relative"]
            )
    first = paths["halfGuard"]
    redo = paths["halfRedo"]["history"]
    require(
        first == baseline["paths"]["halfGuard"]
        and first["history"][:117] == redo[:117]
        and first["rust"]["progress"] < redo[-1][0]
    )
    knots = {v[0] for v in redo}
    prev = 0
    for t, *_ in paths["baseA"]["history"]:
        require(all(k in knots or k > redo[-1][0] for k in [(prev + t) / 2, t]))
        prev = t
    return data


def sources(data, source):
    require(
        data["side"] == "minus"
        and all(data[k] == source[k] for k in ("stored", "chain", "base"))
    )
    rows = data["rows"]
    require(len(rows) == 39)
    for j, z in enumerate(rows, 830):
        w = z["weights"]
        require(z["step"] == j and len(w) == j - 829 and w[-1] == z["direct"])
        require(
            abs(math.fsum(w[:-1]) - z["history"]) < 1e-10
            and abs(math.fsum(w) + z["roundoff"] - 1) < 1e-8
        )
        require(
            0 <= z["residual"] < 1e-10
            and 0 < z["jump_rms_nm"] < math.inf
            and 0 <= z["defect"] < math.inf
        )
        require(all(0 <= z[k] < 1e-15 for k in ("closure_m", "closure_slip_m")))
    return rows


def bounds(x):
    lo, hi, ref_lo, ref_hi = x
    require(
        all(type(i) is int for i in x)
        and 0 <= lo <= hi
        and 0 < ref_lo <= ref_hi
        and hi * 10**6 <= ref_lo
    )
    return {
        "lower_ppb": math.isqrt(lo * 10**18 // ref_hi),
        "upper_ppb": math.isqrt(hi * 10**18 // ref_lo) + 1,
        "status": "below",
    }


def adaptive(data, head, slip):
    require(set(data) == {"4", "5"})
    results = {}
    for level, pair in data.items():
        require(set(pair) == {"minus", "plus"})
        for side, trial in pair.items():
            pin = slip["sides"][side][level]["source"]
            require(trial["base"] == pin["base"] and trial["prior"] == pin["stored"])
            size = 72 * 4 ** int(level)
            require(
                trial["depth"] == int(level)
                and trial["side"] == side
                and trial["chain"] == head
                and trial["last"] == 876
            )
            require(
                0 <= trial["peak_difference_m"] < 1e-10 and len(trial["hash"]) == 64
            )
            require(
                len(trial["stats"]) == len(trial["residual"]) == 48
                and len(trial["steps"]) == 47
            )
            require(all(0 <= x < 1e-10 for x in trial["residual"]))
            full = used = 0
            for j, (step, it, points, count) in enumerate(trial["stats"], 829):
                require(
                    step == j
                    and 1 <= it <= 16
                    and 0 <= points <= size
                    and points % 36 == count % 36 == 0
                    and points <= count <= points * it
                )
                full += size * it
                used += count
            for j, row in enumerate(trial["steps"], 830):
                require(
                    j == row["step"]
                    and bounds(row["squares"]) == row["field"]
                    and bounds(row["signed_squares"]) == row["signed"]
                )
            results[level + side] = {
                "depth": int(level),
                "side": side,
                "full": full,
                "used": used,
                "residual": max(trial["residual"]),
                "peak": trial["peak_difference_m"],
                "rows": [
                    [
                        row["step"],
                        row["field"]["upper_ppb"],
                        row["signed"]["upper_ppb"],
                        *stat[1:],
                        err,
                    ]
                    for row, stat, err in zip(
                        trial["steps"],
                        trial["stats"][1:],
                        trial["residual"][1:],
                        strict=True,
                    )
                ],
            }
    return results
