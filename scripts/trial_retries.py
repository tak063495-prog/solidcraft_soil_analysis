"""Group each accepted interval with the rejected attempts at its start."""

import json
from pathlib import Path

if __package__:
    from . import trial_release
    from .trial_attempts import ACCEPTED, CUTBACK, INJECTED, LABEL, ORDER, number
else:
    import trial_release
    from trial_attempts import ACCEPTED, CUTBACK, INJECTED, LABEL, ORDER, number


def ratios(p):
    out = []
    for value, limit in (
        ("slip_m", "slip_budget_m"),
        ("dissipation_kpa_m", "dissipation_budget_kpa_m"),
    ):
        if number(p[value]) < 0 or number(p[limit]) <= 0:
            raise ValueError("invalid path budget")
        out.append(number(p[value] / p[limit]))
    return out


def stage_groups(stage, refined):
    """The last attempt in every group commits progress. No cross-stage joins."""
    groups = []
    rows = []
    start = 0
    retry = None
    for j, r in enumerate(stage["attempts"]):
        end = number(r["to"])
        ok = r["accepted"]
        if (
            number(r["from"]) != start
            or not start < end <= 1
            or type(ok) is not bool
            or type(r["iterations"]) is not int
            or r["iterations"] < 1
            or number(r["residual"]) < 0
            or (rows and not end < rows[-1][0])
            or (retry is not None and retry != end)
        ):
            raise ValueError("invalid retry interval")
        path = r["path"]
        if (path is not None) != refined or r["reason"] != (
            ACCEPTED if ok else CUTBACK if refined else INJECTED
        ):
            raise ValueError("unexpected retry reason")
        values = [end, r["iterations"], r["residual"]]
        if refined:
            sr, dr = ratios(path)
            target = path["event"]
            over = (
                path["slip_m"] > path["slip_budget_m"]
                or path["dissipation_kpa_m"] > path["dissipation_budget_kpa_m"]
            )
            if path["over_budget"] is not over or ok is not (
                not over and target is None
            ):
                raise ValueError("inconsistent acceptance")
            retry = path["retry"]
            if (ok and retry is not None) or (
                not ok and not start < number(retry) < end
            ):
                raise ValueError("wrong retry target")
            if target is not None:
                t, n = target
                if (
                    not retry <= number(t) < end
                    or type(n) is not int
                    or not 0 <= n < 32
                ):
                    raise ValueError("invalid event target")
            values.extend([sr, dr, target, over])
        rows.append(values)
        if ok:
            groups.append({"start": start, "first": j + 1 - len(rows), "rows": rows})
            rows = []
            start = end
    if rows or start != 1:
        raise ValueError("unfinished stage")
    return groups


def collect(samples, *, version=trial_release.CURRENT):
    if [s["id"] for s in samples] != list(ORDER) or [
        len(s["stages"]) for s in samples
    ] != [3, 3, 7, 7, 9]:
        raise ValueError("expected five complete trials")
    data = []
    for s in samples:
        blocks = []
        for stage in s["stages"]:
            if stage["name"] not in LABEL:
                raise ValueError("unknown trial stage")
            blocks.append(
                {
                    "name": stage["name"],
                    "groups": stage_groups(stage, s["id"] == "WetRefined"),
                }
            )
        data.append({"id": s["id"], "title": s["title"], "stages": blocks})
    groups = [g["rows"] for s in data for stage in s["stages"] for g in stage["groups"]]
    # The 1.0.1 clay column changes the initial rejected step by two iterations.
    totals = (4635, 2539) if version == "1.0.1" else (4633, 2537)
    if (
        [g["name"] for g in data[2]["stages"]] != [g["name"] for g in data[3]["stages"]]
        or len(groups) != 554
        or sum(map(len, groups)) != 1070
        or sum(r[1] for group in groups for r in group) != totals[0]
        or sum(r[1] for group in groups for r in group[:-1]) != totals[1]
    ):
        raise ValueError("unexpected trial iteration summary")
    return data


def render(records, *, version=trial_release.CURRENT):
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf8")
    if template.count("__GROUPS__") != 1 or template.count("__VERSION__") != 1:
        raise ValueError("invalid retries template")
    data = json.dumps(
        [collect(records, version=version), LABEL],
        allow_nan=False,
        ensure_ascii=False,
        separators=(",", ":"),
    )
    return (
        template.replace("試用版 __VERSION__", trial_release.label(version))
        .replace("__GROUPS__", data.replace("<", r"\u003c"))
        .encode()
    )
