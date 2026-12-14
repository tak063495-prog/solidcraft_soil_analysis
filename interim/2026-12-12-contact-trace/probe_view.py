"""Display C-02 slip onset on the 72 common points and expose missed switches."""

import argparse
import csv
import json
import math
from pathlib import Path

from cross_rule import PROBES
from probe_history import COUNT, HEADER, HERE, POINTS, digest, load

PAGE = HERE / "probe-view.html"
FIRST = 829
LAST = 940


def checked(side, summary, rows):
    if (
        len(rows) != COUNT
        or len(summary["probes"]) != POINTS
        or [int(r["increment"]) for r in rows] != list(range(1, COUNT + 1))
    ):
        raise ValueError("missing steps")
    for i, p in enumerate(summary["probes"]):
        x, y, z = p["position"]
        if (
            p["point"] != i
            or not (0 <= x <= 1 and 0 <= y <= 1 and abs(z - 0.5) < 1e-14)
            or not all(FIRST < t <= LAST for t in p["first_sliding"])
        ):
            raise ValueError("wrong probe")
    switches = summary["switches"]
    observed = [int(r["observed"]) for r in rows]
    counts = [0] * COUNT
    for event in switches:
        i = event["increment"] - 1
        if (
            not 0 <= i < COUNT
            or observed[i]
            or not 0 <= event["point"] < POINTS
            or {event["p8"], event["d6"]} != {1, 2}
        ):
            raise ValueError("unexpected state change")
        counts[i] += 1
    if (
        counts != [int(r["different_states"]) for r in rows]
        or sum(observed) != 448
        or len(switches) != summary["different_states"]
    ):
        raise ValueError("different state counts")
    result = []
    for r in rows[FIRST - 1 : LAST]:
        values = [float(r[k]) for k in HEADER[5:9]]
        if (
            not all(math.isfinite(v) and v >= 0 for v in values)
            or r["stage"] != "shear"
            or r["side"] != side
        ):
            raise ValueError("unexpected slip sample")
        result.append([*values, int(r["p8_active_sliding"]), int(r["observed"])])
    return {"probes": summary["probes"], "switches": switches, "steps": result}


def payload():
    meta = HERE / "probe-history.json"
    path = meta.with_suffix(".csv")
    if digest(meta) != PROBES or digest(path) != load(meta)["csv_sha256"]:
        raise ValueError("changed probe replay")
    with path.open(encoding="utf8", newline="") as source:
        reader = csv.DictReader(source)
        if tuple(reader.fieldnames) != HEADER:
            raise ValueError("wrong columns")
        rows = list(reader)
    return {
        "first": FIRST,
        "last": LAST,
        "sides": {
            s: checked(s, summary, [r for r in rows if r["side"] == s])
            for s, summary in load(meta)["sides"].items()
        },
    }


def render(data):
    template = PAGE.with_suffix(".template.html").read_text(encoding="utf8")
    if template.count("@@DATA@@") != 1:
        raise ValueError("bad template")
    return template.replace(
        "@@DATA@@", json.dumps(data, allow_nan=False, separators=(",", ":"))
    ).encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=PAGE)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    raw = render(payload())
    if args.check:
        if args.output.read_bytes() != raw:
            raise ValueError("viewer mismatch")
    else:
        with args.output.open("xb") as f:
            f.write(raw)
