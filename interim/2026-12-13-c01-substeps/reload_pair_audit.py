"""Compare both complete paths against their own controls and their shared prefix."""

import numpy as np
from assess import GRID, STAGES, measure_routes
from current_audit import compare
from dissipation_origin import NAME, decompose, grid
from precision_transfer import exceptions
from reload_pair import alternate, frozen
from roots_audit import audit_trace
from uniform import HERE, LEVELS, level_dir, read, require, sha

SPLIT = STAGES.index("reverse")


def common_trial_prefix(path, level):
    raw = path.read_bytes()
    require(sha(path) == level["trace_sha256"], "trace changed")
    rows = raw.splitlines()
    count = sum(r["attempts"] for r in level["stages"][:SPLIT])
    require(0 < count < len(rows) == level["attempts"], "missing shared stages")
    return rows[:count]


def stage_verdict(route):
    fields = route["fields"]
    complete = all(row["complete"] for row in route["levels"].values())
    scores = [row for v in fields.values() for row in v["by_stage"].values()]
    all_measured = (
        len(fields) == 22
        and all(set(v["by_stage"]) == set(STAGES) for v in fields.values())
        and all(row["points"] == GRID for row in scores)
    )
    require(all_measured == complete, "incorrect stage coverage")
    return {
        "complete": complete,
        "measured": len(scores),
        "passed": sum(row["meets"] is True for row in scores),
        "exceptions": exceptions(route),
        "all_passed": complete
        and route["finite_three_level_gate"]
        and all(row["meets"] is True for row in scores),
    }


def audit(base, work):
    driver = frozen(base, work)
    previous = read(HERE / "reload.json")
    old = read(HERE / "current.json")["routes"]["alternate"]
    for n in LEVELS:
        require(
            read(level_dir(work, "alternate", n, True) / "input.json") == alternate(n),
            "different second input",
        )
    # Recompute both scores, independent balances, and all 22 common fields.
    result = measure_routes(work, driver, refine_local=True)
    first, second = (result["routes"][key] for key in ("original", "alternate"))
    require(first["fields"] == previous["fields"], "original scores changed")
    checks = {}
    changes = {}
    histories = []
    for n in LEVELS:
        key = str(n)
        left, right = (level_dir(work, r, n, True) for r in ("original", "alternate"))
        a, b = first["levels"][key], second["levels"][key]
        saved = previous["levels"][key]
        require(
            a == {k: v for k, v in saved.items() if k != "closing_audit"},
            "original history changed",
        )
        trace = common_trial_prefix(left / "trace.jsonl", a)
        require(
            trace == common_trial_prefix(right / "trace.jsonl", b),
            "trial prefix differs",
        )
        checks[key] = len(trace)
        b["closing_audit"] = audit_trace(right, b["trace_sha256"])
        changes[key] = compare(
            level_dir(base, "alternate", n, True), right, old["levels"][key], b
        )
        if b["complete"]:
            histories.append(grid(right / "dissipation.jsonl", b))
    detail = None
    if len(histories) == len(LEVELS):
        detail = decompose(np.stack(histories))
        require(
            {"points": GRID, **detail["cumulative"]}
            == second["fields"][NAME]["by_stage"]["return"],
            "inconsistent cumulative dissipation",
        )
    require(driver == frozen(base, work), "solver changed")
    return {
        "driver_sha256": driver["driver_sha256"],
        "original_sha256": sha(HERE / "reload.json"),
        "baseline_sha256": sha(HERE / "current.json"),
        "shared_prefix_attempts": checks,
        "shared_prefix_coordinates": SPLIT * GRID,
        "original": stage_verdict(first),
        "alternate": stage_verdict(second),
        "baseline_exceptions": exceptions(old),
        "changes": changes,
        "return_decomposition": detail,
        "report": second,
    }
