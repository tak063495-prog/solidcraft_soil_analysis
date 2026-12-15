"""Audit the five trial loading paths without counting rejected trials as progress."""

import argparse
import json
import math
from collections import Counter
from pathlib import Path

if __package__:
    from . import trial_release
    from .trial_sheet import LABEL, ORDER
else:
    import trial_release
    from trial_sheet import LABEL, ORDER

ACCEPTED = "converged_material_force"
INJECTED = "verification_injected_rejection_after_convergence"
CUTBACK = "joint_global_path_error_cutback"


def number(x):
    if type(x) not in (int, float) or not math.isfinite(x):
        raise ValueError("invalid attempt number")
    return x


def path_error(audit, start, end, accepted):
    """Match the local error and friction-event tests independently."""
    slip = audit["slip_errors_m"]
    diss = audit["dissipation_errors_kpa_m"]
    statuses = [audit[k + "_status"] for k in ("old", "midpoint", "coarse", "fine")]
    if (
        any(len(x) != 32 for x in [slip, diss, *statuses])
        or any(len(x) != 3 for x in slip)
        or any(
            state not in ("slip", "open", "stick") for row in statuses for state in row
        )
    ):
        raise ValueError("invalid path points")
    points = list(zip(*statuses, strict=True))
    hidden = sum(a == c and a != b for a, b, c, _ in points)
    disagreement = sum(c != d for _, _, c, d in points)
    if (
        hidden != audit["hidden_midpoint_switch_points"]
        or disagreement != audit["endpoint_disagreement_points"]
        or number(audit["actual_increment"]) != end - start
        or number(audit["midpoint_progress"]) != (start + end) / 2
    ):
        raise ValueError("different path or point state")
    s = max(abs(number(x)) for row in slip for x in row)
    d = max(abs(number(x)) for x in diss)
    s_limit = number(audit["slip_budget_m"])
    d_limit = number(audit["dissipation_budget_kpa_m"])
    if (
        s != number(audit["maximum_slip_error_m"])
        or d != number(audit["maximum_dissipation_error_kpa_m"])
        or min(s_limit, d_limit) <= 0
    ):
        raise ValueError("invalid path maxima or budget")
    exceeded = s > s_limit or d > d_limit
    target = audit.get("friction_event_target")
    if target is not None:
        t, point = target
        if type(point) is not int or not 0 <= point < 32 or not start < number(t) < end:
            raise ValueError("invalid friction event")
    reject = exceeded or target is not None
    if audit["reject"] is not reject or accepted is not (not reject):
        raise ValueError("different path decision")
    retry = None
    if reject:
        retry = start + number(audit["proposed_increment"])
        if not start < retry < end or (target is not None and retry > target[0]):
            raise ValueError("invalid retry target")
    return {
        "slip_m": s,
        "slip_budget_m": s_limit,
        "dissipation_kpa_m": d,
        "dissipation_budget_kpa_m": d_limit,
        "over_budget": exceeded,
        "event": target,
        "event_states": list(points[target[1]]) if target is not None else None,
        "retry": retry,
        "hidden": hidden,
        "disagreement": disagreement,
    }


def case(name, result):
    if name not in ORDER or result["complete"] is not True:
        raise ValueError("unknown or incomplete trial")
    frames = [f["name"] for f in result["frames"]]
    if (
        not frames
        or frames[0] != "initial_equilibrated"
        or len(set(frames)) != len(frames)
    ):
        raise ValueError("invalid frame order")
    geo = result["geostatic"]
    if geo["complete"] is not True or number(geo["progress"]) != 1:
        raise ValueError("incomplete geostatic analysis")
    initial = stages(name, ["geostatic_equilibration"], geo["attempts"], initial=True)
    initial[0]["name"] = frames[0]
    return initial + stages(name, frames[1:], result["attempts"])


def stages(name, frames, attempts, *, initial=False):
    groups = [[] for _ in frames]
    pos = 0
    committed = 0
    retry = None
    for index, x in enumerate(attempts):
        a, b = number(x["progress_from"]), number(x["progress_to"])
        if (
            pos >= len(groups)
            or x["stage"] != frames[pos]
            or a != committed
            or not 0 <= a < b <= 1
            or retry is not None
            and b != retry
        ):
            raise ValueError("discontinuous attempt history")
        ok = x["accepted"]
        steps = x["newton_iterations"]
        residual = number(x["relative_force_residual"])
        if (
            type(ok) is not bool
            or type(steps) is not int
            or steps <= 0
            or residual < 0
            or x["committed_state_unchanged_on_rejection"] is not (not ok)
        ):
            raise ValueError("invalid attempt or rollback")
        audit = x.get("joint_path_error")
        if (audit is not None) != (name == "WetRefined"):
            raise ValueError("missing or unexpected path comparison")
        detail = path_error(audit, a, b, ok) if audit is not None else None
        expected = ACCEPTED if ok else CUTBACK if detail else INJECTED
        injection_cases = (
            ("Column", "MccColumn") if initial else ("WetCycle", "SeepageReset")
        )
        if x["reason"] != expected or (
            expected == INJECTED and name not in injection_cases
        ):
            raise ValueError("unexpected attempt reason")
        retry = detail["retry"] if detail else None
        groups[pos].append(
            {
                "index": index,
                "from": a,
                "to": b,
                "accepted": ok,
                "reason": expected,
                "iterations": steps,
                "residual": residual,
                "path": detail,
            }
        )
        if ok:
            if b == 1:
                pos += 1
                committed = 0
            else:
                committed = b
    if pos != len(groups) or not groups:
        raise ValueError("incomplete stage")
    return [
        {"name": stage, "attempts": rows}
        for stage, rows in zip(frames, groups, strict=True)
    ]


def counts(stage):
    out = Counter()
    for row in stage["attempts"]:
        out["attempts"] += 1
        out["iterations"] += row["iterations"]
        if row["accepted"]:
            out["accepted"] += 1
        elif row["reason"] == INJECTED:
            out["injected"] += 1
        else:
            path = row["path"]
            event = path["event"]
            out[
                "both"
                if event and path["over_budget"]
                else "event_only"
                if event
                else "budget_only"
            ] += 1
            if event and path["retry"] < event[0]:
                out["before_event"] += 1
    return out


def sample_data(sample, result):
    stages = case(sample["id"], result)
    if [x["name"] for x in stages] != [x["name"] for x in sample["frames"]]:
        raise ValueError("different attempt stage order")
    totals = sum((counts(g) for g in stages), Counter())
    if (
        totals["accepted"] != sample["accepted"]
        or totals["attempts"] - totals["accepted"] != sample["rejected"]
    ):
        raise ValueError("different trial totals")
    return {"id": sample["id"], "title": sample["title"], "stages": stages}


def catalog(samples, jobs, fingerprint):
    data = []
    for sample in samples:
        raw = (jobs / sample["id"] / "stage-results.json").read_bytes()
        if fingerprint(raw) != sample["fingerprint"]:
            raise ValueError("changed trial record")
        data.append(sample_data(sample, json.loads(raw)))
    return data


def render(data, *, version=trial_release.CURRENT):
    if (
        [s["id"] for s in data] != list(ORDER)
        or [len(s["stages"]) for s in data] != [3, 3, 7, 7, 9]
        or [g["name"] for g in data[2]["stages"]]
        != [g["name"] for g in data[3]["stages"]]
        or any(g["name"] not in LABEL for s in data for g in s["stages"])
    ):
        raise ValueError("expected complete trial stages")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf8")
    if template.count("__ATTEMPTS__") != 1 or template.count("__VERSION__") != 1:
        raise ValueError("invalid attempts template")
    enabled = version != "1.23"
    template = template.replace(
        "__EVENT_LINK__",
        '<br><a id="eventMap" href="events.html">この位置を接触面で調べる →</a>'
        if enabled
        else "",
    ).replace(
        "__EVENT_ACTION__",
        '$("eventMap").href="events.html#trial/"+stage+"/"+index;' if enabled else "",
    )
    grouped = version not in ("1.23", "1.24")
    template = template.replace(
        "__GROUP_LINK__",
        '<p style="margin-top:8px"><a href="retries.html" id="groupLink">この試行を含む受理までの経過を見る →</a></p>'
        if grouped
        else "",
    ).replace(
        "__GROUP_ACTION__",
        '$("groupLink").href="retries.html#"+[s.id,stage,index,"all"].join("/");'
        if grouped
        else "",
    )
    raw = json.dumps(
        [data, LABEL], ensure_ascii=False, allow_nan=False, separators=(",", ":")
    )
    return (
        template.replace("試用版 __VERSION__", trial_release.label(version))
        .replace("__ATTEMPTS__", raw.replace("<", r"\u003c"))
        .encode()
    )


def main(folder, compare=()):
    total = Counter()
    for name in ORDER:
        result = json.loads((folder / name / "stage-results.json").read_bytes())
        groups = case(name, result)
        for other in compare:
            check = json.loads((other / name / "stage-results.json").read_bytes())
            if case(name, check) != groups:
                raise ValueError(f"{name}: different attempt history in {other}")
        for group in groups:
            stats = counts(group)
            print(name, group["name"], dict(stats))
            total.update(stats)
    print("all", dict(total))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--compare", action="append", type=Path, default=[])
    args = parser.parse_args()
    main(args.folder, args.compare)
