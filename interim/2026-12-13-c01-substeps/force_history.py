"""Attribute C-01 recontact force differences to the interval when slip occurred."""

import argparse
import json
from pathlib import Path

import numpy as np
from force_transfer import GRID, LEVELS, RESULT, compute, read, require, sha, source
from route_report import HERE

HISTORY = HERE / "force-history.json"
TEMPLATE = HERE / "force-history.template.html"
PAGE = HERE / "force-history.html"


def interval_trials(path):
    counts = np.zeros((GRID, 2), dtype=int)
    left = 0.0
    for raw in path.read_bytes().splitlines():
        r = json.loads(raw)
        if r["stage"] != "recontact":
            continue
        i = int(left * GRID)
        require(
            left == r["from"]
            and left < r["to"] <= (i + 1) / GRID
            and type(r["accepted"]) is bool,
            "non-nested trial",
        )
        counts[i, int(not r["accepted"])] += 1
        if r["accepted"]:
            left = r["to"]
        else:
            require(r["rolled_back"], "unconfirmed rollback")
    require(left == 1 and (counts[:, 0] > 0).all(), "incomplete recontact")
    return counts


def split_slip(maps, force, inc):
    """Distribute sum_t y(t) * M(t) delta_s(t) over the differences of delta_s."""
    require(
        inc.ndim == 4
        and inc.shape[0] == 3
        and inc.shape[1:] == maps.shape
        and force.shape == (2, len(maps)),
        "unexpected slip layout",
    )
    require(all(np.isfinite(a).all() for a in (inc, maps, force)), "nonfinite transfer")
    future = np.cumsum((force[:, :, None, None] * maps[None])[:, ::-1], axis=1)[:, ::-1]
    delta = -np.diff(inc, axis=0)
    step = np.diff(delta, axis=1, prepend=np.zeros_like(delta[:, :1]))
    return (future * step).sum(axis=-1)


def summarize(op, resp, check, counts):
    force = resp["force"]
    first = resp["first"]
    begin = int(first.min())
    slip = split_slip(resp["maps"], force, resp["inc"])
    seen = np.arange(GRID)[:, None] >= first[None, :]
    require(not slip[:, ~seen].any(), "slip before closure")
    anchor = (force[:, :, None, None] * resp["ref"]).sum(axis=(1, 3))
    for values, part in ((anchor, "anchor"), (slip.sum(axis=1), "slip")):
        target = np.array([point[part]["dot_kn2"] for point in check["points"]]).T
        require(
            np.allclose(values, target, rtol=1e-10, atol=1e-23),
            "different point contribution",
        )
    first_mask = np.arange(GRID)[:, None] == first[None, :]
    init = slip[:, first_mask].sum(axis=1)
    tail = slip[:, seen & ~first_mask].sum(axis=1)
    total = np.array(check["all_points"]["slip"]["dot_kn2"])
    require(np.allclose(init + tail, total, rtol=1e-11, atol=1e-23), "incomplete slip")
    return {
        "first_grid": begin + 1,
        "first": (first + 1).tolist(),
        "xy_m": [p["position_m"][:2] for p in op.system.points],
        "anchor_mn2": (anchor * 1e12).tolist(),
        "initial_slip_mn2": (init * 1e12).tolist(),
        "later_slip_mn2": (tail * 1e12).tolist(),
        "rows": [
            {
                "grid": i + 1,
                "attempts": counts[:, i].tolist(),
                "y_mn": (force[:, i] * 1e6).tolist(),
                "slip_mn2": (slip[:, i] * 1e12).tolist(),
            }
            for i in range(begin, GRID)
        ],
    }


def measure(work):
    previous = read(RESULT)
    routes = {}
    for name, (op, response, data) in compute(work).items():
        require(data == previous["routes"][name], "inconsistent reference")
        counts = np.array(
            [interval_trials(source(work, name, n) / "trace.jsonl") for n in LEVELS]
        )
        routes[name] = summarize(op, response, data, counts)
        if name == "original":
            baseline = counts
        if name == "alternate":
            require(
                np.array_equal(baseline, counts) and routes[name] == routes["original"],
                "different common history",
            )
    del routes["alternate"]
    return {"source_sha256": sha(RESULT), "routes": routes}


def render():
    history = read(HISTORY)
    require(history["source_sha256"] == sha(RESULT), "different source")
    template = TEMPLATE.read_text(encoding="utf8")
    require(template.count("@@DATA@@") == 1, "invalid template")
    return template.replace(
        "@@DATA@@",
        json.dumps(history["routes"], separators=(",", ":"), allow_nan=False).replace(
            "<", "\\u003c"
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--page", action="store_true")
    args = cli.parse_args()
    data = measure(args.work)
    if args.check:
        require(data == read(HISTORY), "different history")
    else:
        with HISTORY.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(data, indent=2, allow_nan=False), file=f)
    if args.page:
        if args.check:
            require(PAGE.read_bytes() == render().encode(), "changed page")
        else:
            with PAGE.open("x", encoding="utf8", newline="\n") as f:
                f.write(render())
