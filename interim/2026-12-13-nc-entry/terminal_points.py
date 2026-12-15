"""Rebuild both material batch scores from the archived per-point comparisons."""

import json
import math
from collections import Counter

from entry import HERE, require, sha
from terminal_batches import MODES, PARENTS, PARTITIONS
from terminal_parents import TRIALS
from terminal_partitions import COUNT, LEVELS, LIMIT, score

POINTS = HERE / "evidence/terminal-points.json"
BATCHES = HERE / "evidence/terminal-batches.json"
FIELDS = ("stress", "pressure", "tangent")


def compare_points(rows, mode):
    require(mode in MODES and len(rows) == COUNT, "wrong comparison")
    cost = changed = 0
    stopped = []
    values = []
    for i, (n, f, base, selected) in enumerate(rows):
        require(
            type(n) is int and n in (1, 4) and type(f) is int and f in LEVELS[1:],
            "wrong level",
        )
        if base is None:
            stopped.append(i)
        for delta in [selected] if base is None else [base, selected]:
            require(
                type(delta) is list
                and len(delta) == len(FIELDS)
                and all(
                    type(v) in (int, float) and math.isfinite(v) and v >= 0
                    for v in delta
                ),
                "invalid relative gap",
            )
        use = mode == "all" or base is None
        v = selected if use else base
        values.append({"point": i, "delta": dict(zip(FIELDS, v, strict=True))})
        changed += use
        cost += n * (f if use else 1)
    require(stopped == [351], "different original failure")
    return {
        "vs_256": score(values, "delta"),
        "changed": changed,
        "final_substeps": cost,
    }


def validated():
    summary = json.loads(BATCHES.read_bytes())
    a, b, data = PARENTS.read_bytes(), PARTITIONS.read_bytes(), POINTS.read_bytes()
    require(
        summary["limit"] == LIMIT
        and summary["global_trials_added"] == 0
        and [summary[k + "_sha256"] for k in ("parents", "partitions", "points")]
        == [sha(a), sha(b), sha(data)],
        "missing or changed comparison",
    )
    sources, groups, points = json.loads(a), json.loads(b), json.loads(data)
    require(
        groups["reference_factor"] == 256
        and groups["limit"] == LIMIT
        and list(points) == list(map(str, TRIALS))
        and len(summary["runs"]) == len(TRIALS) * len(MODES),
        "incomplete set",
    )
    output = []
    for j, (t, parent, group) in enumerate(
        zip(TRIALS, sources["results"], groups["groups"], strict=True)
    ):
        rows = points[str(t)]
        require(
            t == parent["trial"] == group["trial"]
            and group["count"] == COUNT
            and group["choices"] == dict(Counter(str(r[1]) for r in rows)),
            "wrong selection count",
        )
        (failed,) = group["original_failures"]
        for ref in (failed, group["point_272"]):
            n, f, _, after = rows[ref["point"]]
            require(
                [n, f, after]
                == [
                    ref["initial"],
                    ref["factor"],
                    [ref["selected_vs_256"][k] for k in FIELDS],
                ],
                "wrong monitored point",
            )
        for k, mode in enumerate(MODES):
            result = summary["runs"][j * len(MODES) + k]
            computed = compare_points(rows, mode)
            require(
                result["trial"] == t
                and result["mode"] == mode
                and all(result[key] == value for key, value in computed.items()),
                "wrong batch result",
            )
            if mode == "all":
                require(
                    computed["vs_256"] == group["selected_vs_256"],
                    "wrong point selection",
                )
        output.append(
            {
                "trial": t,
                "series": parent["series"],
                "width": parent["width_m"],
                "points": rows,
            }
        )
    return output


if __name__ == "__main__":
    for group in validated():
        for mode in MODES:
            check = compare_points(group["points"], mode)
            print(
                group["trial"], mode, check["vs_256"]["within"], check["final_substeps"]
            )
