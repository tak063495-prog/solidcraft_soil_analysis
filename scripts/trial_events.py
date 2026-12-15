"""Place retry targets from trial 04 on the checked joint quadrature geometry."""

import json
import math
from fractions import Fraction
from pathlib import Path

if __package__:
    from . import trial_joint, trial_release
    from .trial_sheet import LABEL
else:
    import trial_joint
    import trial_release
    from trial_sheet import LABEL


def progress_bin(value):
    if type(value) not in (int, float) or not math.isfinite(value) or not 0 < value < 1:
        raise ValueError("invalid event progress")
    return int(Fraction(value) * 10)


def collect(sample, points):
    trial_joint.geometry(points, 32)
    if sample["id"] != "WetRefined" or len(sample["stages"]) != 7:
        raise ValueError("expected trial 04")
    events = []
    other = []
    stages = []
    # The legend, example filter and totals in the packaged guide refer to this recording.
    summary = []
    for i, group in enumerate(sample["stages"]):
        stages.append(group["name"])
        start = len(events)
        attempts = group["attempts"]
        for j, r in enumerate(attempts):
            p = r["path"]
            if (
                not p
                or type(p["over_budget"]) is not bool
                or r["accepted"] is not (not p["over_budget"] and p["event"] is None)
            ):
                raise ValueError("wrong decision")
            if r["accepted"]:
                continue
            if (
                j + 1 == len(attempts)
                or attempts[j + 1]["from"] != r["from"]
                or attempts[j + 1]["to"] != p["retry"]
            ):
                raise ValueError("different retry")
            if p["event"] is None:
                other.append([i, j])
                continue
            t, n = p["event"]
            if (
                type(n) is not int
                or not 0 <= n < len(points)
                or not r["from"] < p["retry"] <= t < r["to"]
                or not isinstance(p["event_states"], list)
                or len(p["event_states"]) != 4
                or any(s not in trial_joint.STATUS for s in p["event_states"])
            ):
                raise ValueError("invalid location")
            events.append(
                [
                    i,
                    j,
                    n,
                    progress_bin(t),
                    r["from"],
                    r["to"],
                    t,
                    p["retry"],
                    int(p["over_budget"]),
                    *p["event_states"],
                ]
            )
        rows = events[start:]
        summary.append(
            (
                group["name"],
                len(rows),
                sum(r[8] for r in rows),
                sum(r[7] < r[6] for r in rows),
            )
        )
    if other != [[5, 68]] or summary != [
        ("initial_equilibrated", 0, 0, 0),
        ("shear", 33, 0, 0),
        ("open", 129, 84, 39),
        ("recontact", 87, 61, 0),
        ("reverse", 0, 0, 0),
        ("reload", 173, 107, 40),
        ("return", 85, 47, 0),
    ]:
        raise ValueError("different trial 04 counts")
    return {
        "stages": stages,
        "points": [[*p["xyz"], p["face"]] for p in points],
        "events": events,
        "other": other,
    }


def render(data, folder, *, version=trial_release.CURRENT):
    (sample,) = [s for s in data if s["id"] == "WetRefined"]
    info = collect(sample, trial_joint.case(folder, "WetRefined")["points"])
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf8")
    if template.count("__EVENTS__") != 1 or template.count("__VERSION__") != 1:
        raise ValueError("invalid events template")
    text = json.dumps(
        [info, LABEL], ensure_ascii=False, allow_nan=False, separators=(",", ":")
    )
    return (
        template.replace("試用版 __VERSION__", trial_release.label(version))
        .replace("__EVENTS__", text.replace("<", r"\u003c"))
        .encode()
    )
