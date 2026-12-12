"""Recheck the trial sequence and score 22 fields on common accepted grids."""

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np

from uniform import (
    CAP,
    PIECES,
    GROUND,
    MESH,
    LEVELS,
    ROUTES,
    Fields,
    binary,
    level_dir,
    original,
    path_case,
    read,
    require,
    save,
    sha,
)
from c01_retry_metrics import CATEGORIES, STAGES, History, observed
from balance import LIMITS, reassemble

GRID = 256
SLIP = 1e-4 / 1024**2


def check_stage(name, result, rows, n):
    require(
        result["stage"] == name and len(rows) == result["attempts"] <= CAP,
        "attempt count",
    )
    old = 0.0
    rebalance = [0, 0, 0]
    accepted = []
    rejected = Counter()
    worst_slip = worst_work = worst_force = 0.0
    for a in rows:
        start, end = a["from"], a["to"]
        require(
            a["stage"] == name and start == old and start < end <= 1.0,
            "invalid parent or trial",
        )
        p = a["path"]
        if p:
            require(
                p["slip_budget"] == SLIP and p["work_budget"] == 0.01 / n**2,
                "wrong local budget",
            )
            require(p["midpoint"] == start + (end - start) * 0.5, "invalid midpoint")
            for j, r in enumerate(p["rebalance"] or [None] * 3):
                if r is not None:
                    require(r > 1e-10, "unexpected corrector")
                    rebalance[j] += 1
        if a["accepted"]:
            require(
                not a["rolled_back"] and p and not p["rejected"],
                "invalid accepted state",
            )
            require(0 <= a["residual"] <= 1e-10, "force")
            require(
                0 <= p["slip"] <= SLIP and 0 <= p["work"] <= 0.01 / n**2, "path budget"
            )
            worst_force = max(worst_force, a["residual"])
            worst_slip = max(worst_slip, p["slip"] / SLIP)
            worst_work = max(worst_work, p["work"] / (0.01 / n**2))
            accepted.append(end)
            old = end
        else:
            require(a["rolled_back"], "lost rollback")
            rejected[a["reason"]] += 1
    require(
        result["rejections"] == dict(rejected) and result["accepted"] == len(accepted),
        "counts",
    )
    require(
        result["last_accepted"] == (old or None) and result["max_force"] == worst_force,
        "final point",
    )
    require(
        result.get("reequilibrated_coarse_mid_fine", [0] * 3) == rebalance,
        "correction counters",
    )
    actual = [t for t in accepted if (t * n).is_integer()]
    require(
        actual == [i / n for i in range(1, int(old * n) + 1)],
        "prescribed coordinate skipped",
    )
    return dict(
        **result, max_slip_ratio=worst_slip, max_work_ratio=worst_work
    ), accepted


def audit(work, route, n, *, refine_local=False):
    folder = level_dir(work, route, n, refine_local)
    case = path_case(route, n, refine_local=refine_local)
    return audit_case(folder, n, case, original(route, n))


def audit_case(folder, n, case, reference):
    require(read(folder / "input.json") == case, "wrong case")
    result = read(folder / "result.json")
    require(
        result["seed_queries"] == result["arc_reviews"] == 0, "unexpected intervention"
    )
    require([s["stage"] for s in result["stages"]] == list(STAGES), "wrong stage order")
    history = History(folder / "fields", "native", GRID, result["stages"])
    expected = Fields(folder / "fields", GRID, "native").shapes
    require(
        {k: tuple(v["shape"]) for k, v in history.meta["fields"].items()} == expected,
        "field layout",
    )
    raw = folder / "trace.jsonl"
    rows = list(map(json.loads, raw.read_bytes().splitlines()))
    records = []
    anchors = []
    offset = 0
    complete = True
    for j, (name, s) in enumerate(zip(STAGES, result["stages"], strict=True)):
        count = s["attempts"]
        require(complete or count == 0, "trial after failed stage")
        stage, times = check_stage(name, s, rows[offset : offset + count], n)
        complete = complete and s["last_accepted"] == 1.0
        records.append(stage)
        offset += count
        anchors.extend((j, t) for t in times)
    require(
        complete == result["complete"] and complete == (result["stop"] is None),
        "completion flag",
    )
    require(len(rows) == offset, "unreported attempt")
    grid = history.grid("plastic_dissipation", GRID)
    index = 0
    last = np.zeros(32)
    with (folder / "dissipation.jsonl").open("rb") as stream:
        for (stage, t), line in zip(anchors, stream, strict=True):
            j, progress, values = json.loads(line)
            require((j, progress) == (stage, t), "accepted path mismatch")
            array = np.asarray(values)
            require(
                array.shape == (32,)
                and np.all(np.isfinite(array))
                and np.all(array >= last),
                "dissipation decreased",
            )
            last = array
            if (progress * GRID).is_integer():
                require(np.array_equal(grid[index], array), "dissipation grid mismatch")
                index += 1
    require(index == history.count, "missing grid point")
    report = dict(
        reassembly=reassemble(history, case),
        input_sha256=sha(folder / "input.json"),
        source_sha256=sha(reference),
        trace_sha256=sha(raw),
        dissipation_sha256=sha(folder / "dissipation.jsonl"),
        result_sha256=sha(folder / "result.json"),
        accepted=len(anchors),
        attempts=len(rows),
        complete=complete,
        stop=result["stop"],
        stages=records,
        fields=history.meta,
    )
    return report, history


def metric(name, a, b, c):
    for value in (a, b, c):
        require(
            np.isfinite(value).all() and value.shape == a.shape, "invalid field values"
        )
    if name in CATEGORIES:
        counts = [int(np.count_nonzero(a != b)), int(np.count_nonzero(b != c))]
        return dict(mismatches=counts, meets=bool(len(a)) and counts == [0, 0])
    m = observed(a, b, c)
    return dict(**m, meets=m["trend"] in ("decreasing_aligned", "identical"))


def score(histories):
    require(len(histories) == 3, "need three levels")
    count = min(h.count for h in histories)
    names = list(histories[0].meta["fields"])
    require(
        len(names) == 22
        and all(h.meta["fields"].keys() == set(names) for h in histories),
        "missing fields",
    )
    report = {}
    for name in names:
        series = [h.grid(name, GRID)[:count] for h in histories]
        by_stage = {}
        for j, stage in enumerate(STAGES):
            subset = [s[j * GRID : (j + 1) * GRID] for s in series]
            if len(subset[0]):
                by_stage[stage] = dict(points=len(subset[0]), **metric(name, *subset))
        report[name] = dict(common=metric(name, *series), by_stage=by_stage)
    ok = sum(int(m["common"]["meets"]) for m in report.values())
    return dict(
        common_coordinates=count,
        meets_on_prefix=ok,
        finite_three_level_gate=count == GRID * len(STAGES) and ok == 22,
        fields=report,
    )


def measured_paths(work, *, refine_local=False):
    build = read(work / "build.json")
    require(
        sha(binary(work)) == build["driver_sha256"]
        and build["cap"] == CAP
        and build["pieces"] == PIECES,
        "wrong build",
    )
    for f, digest in build["compiled"].items():
        require(sha(work / f) == digest, "changed compiled source")
    return measure_routes(work, build, refine_local=refine_local)


def measure_routes(work, build, *, refine_local):
    """Apply identical history checks and scoring after the caller verifies the build."""
    routes = {}
    first = {}
    for route in ROUTES:
        reports = {}
        series = []
        for n in LEVELS:
            summary, history = audit(work, route, n, refine_local=refine_local)
            if route == ROUTES[0]:
                first[n] = history
            else:
                previous = first[n]
                # Inputs diverge only at the start of reverse.
                require(
                    min(previous.count, history.count) >= 4 * GRID,
                    "incomplete common stages",
                )
                for name in history.meta["fields"]:
                    require(
                        np.array_equal(
                            previous.grid(name, GRID)[: 4 * GRID],
                            history.grid(name, GRID)[: 4 * GRID],
                        ),
                        f"{n} paired prefix differs: {name}",
                    )
            series.append(history)
            reports[str(n)] = summary
            print(route, n, summary["attempts"], summary["complete"], flush=True)
        fields = score(series)
        routes[route] = dict(levels=reports, **fields)
        print(
            route,
            fields["meets_on_prefix"],
            fields["common_coordinates"],
            fields["fields"]["plastic_slip"]["common"],
            flush=True,
        )
    report = dict(
        mesh_sha256=sha(MESH),
        ground_sha256=sha(GROUND),
        build=build,
        routes=routes,
        independent_limits=LIMITS,
    )
    return report


def all_paths(work, *, refine_local=False):
    report = measured_paths(work, refine_local=refine_local)
    build = report["build"]
    routes = report["routes"]
    if refine_local:
        fixed = read(work / "report.json")
        require(fixed["build"] == build, "wrong fixed study")
        for route in ROUTES:
            original = fixed["routes"][route]["levels"]["1024"].copy()
            if "closure_width_ratio" in build:
                # closure.py appends this independent mask-based replay after
                # all_paths. Verify it again before comparing the common level.
                from closure import trace

                require(
                    original.pop("crossing_audit")
                    == trace(work / (route + "1024"), 1024),
                    "different closure replay",
                )
            require(
                routes[route]["levels"]["1024"] == original,
                "finest level changed",
            )
        report.update(
            local_floor_by_level={str(n): n // 32 for n in LEVELS},
            fixed_sha256=sha(work / "report.json"),
        )
    return report


if __name__ == "__main__":
    require(__debug__, "enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--refine-local", action="store_true")
    args = cli.parse_args()
    save(args.output, all_paths(args.work, refine_local=args.refine_local))
