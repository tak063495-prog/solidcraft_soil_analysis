"""Publish only checked C-02 force envelopes and the per-node correction vectors."""

import argparse
import json

import numpy as np
from chain_balance import (
    ATTO,
    HASHES,
    HERE,
    INPUT,
    LIMIT,
    REFINED,
    STEP,
    TRANSFER,
    digest,
    geometry,
    load,
    output,
)
from direction_balance import prior_files, refinement
from first_slip import OUT as ONSET
from slip_balance import START
from slip_transfer import PIN

OUT = HERE / "contact-travel" / "chain-view.html"
LAST = 834
EXTENDED = 840
RANGE = OUT.with_name("chain-range.html")
LATEST = 843
RESUMED = OUT.with_name("chain-resumed.html")


def nodes():
    g = geometry()
    free = np.isnan(g.constraint).reshape(250, 3)
    if not np.all(free == free[:, 0, None]) or free.sum() != 600:
        raise ValueError("unexpected constraints")
    grid = [None] * 200
    order = []
    for i in np.flatnonzero(free[:, 0]):
        x, y, z = g.nodes[i] * [4, 4, 8]
        if not (
            0 <= x <= 4
            and 0 <= y <= 4
            and (1 <= z <= 4 if i < 125 else 4 <= z <= 7)
            and all(v == int(v) for v in (x, y, z))
        ):
            raise ValueError("unexpected free node")
        index = int(25 * (z - 1 + int(i >= 125)) + 5 * (4 - y) + x)
        if grid[index] is not None:
            raise ValueError("repeated grid entry")
        grid[index] = int(i)
        order.append(index)
    return grid, np.argsort(order)


def envelope(a):
    if a["status"] == "below" and 0 <= a["lower"] <= a["upper"] < LIMIT * ATTO:
        return [a["lower"], a["upper"]]
    if a["status"] == "exceeds" and LIMIT * ATTO < a["lower"] <= a["upper"] < 2**53:
        return [a["lower"], a["upper"]]
    raise ValueError("invalid gate")


def payload(last=LAST):
    if digest(REFINED) != PIN or digest(TRANSFER) != INPUT or digest(ONSET) != START:
        raise ValueError("unexpected onset data")
    grid, order = nodes()
    data = {"nodes": grid, "onset": {}, "steps": []}
    previous = INPUT
    files = prior_files(last + 1)
    for step in range(STEP, last + 1):
        file = REFINED if step == STEP else files.get(step, output(step))
        report = load(file)
        if (
            report["step"] != step
            or report["units"] != ATTO
            or (step != STEP and report["prior"] != previous)
        ):
            raise ValueError("inconsistent step history")
        if step != STEP:
            previous = digest(file)
        for side in HASHES:
            row = report["sides"][side]
            if step == STEP:
                cases = load(ONSET)["cases"][side]
                data["onset"][side] = [
                    envelope(cases[k]["rows"][-1]) for k in ("p8", "4", "5", "6")
                ]
                if row["before"] != cases["6"]["rows"][-1]:
                    raise ValueError("wrong initial force")
            saved = row.get("saved", row["before"])
            if (
                saved["status"] != "exceeds"
                or row["before"]["status"] != "exceeds"
                or row["after"]["status"] != "below"
            ):
                raise ValueError("wrong summary")
            if step == 841:
                initial = refinement(step)["sides"][side]
                a = initial["after"]
                if (
                    initial["saved"] != saved
                    or initial["before"] != row["before"]
                    or a["status"] != "unresolved"
                    or not 0
                    <= a["lower"]
                    < LIMIT * ATTO
                    < a["upper"]
                    < 2 * LIMIT * ATTO
                ):
                    raise ValueError("inconsistent refinement comparison")
                data.setdefault("initial", {})[side] = [a["lower"], a["upper"]]
            ticks = row["correction"]
            if len(ticks) != 600 or any(
                type(t) is not int or abs(t) > 10**9 for t in ticks
            ):
                raise ValueError("malformed correction")
            data["steps"].append(
                {
                    "step": step,
                    "side": side,
                    "saved": envelope(saved),
                    "before": envelope(row["before"]),
                    "after": envelope(row["after"]),
                    "history": row["after"].get("history_upper", 0),
                    "error": row["corrected_error_upper"],
                    "change": row["change_upper"],
                    "ticks": np.array(ticks).reshape(200, 3)[order].tolist(),
                }
            )
    return data


def render(last=LAST):
    data = payload(last)
    steps = last - STEP + 1
    scale = 20 if last == LAST else 50 if last == EXTENDED else 100
    if any(
        row[field][1] > scale * LIMIT * ATTO
        for row in data["steps"]
        for field in ("saved", "before", "after")
    ):
        raise ValueError("force beyond chart scale")
    template = (HERE / "chain_view.html").read_text(encoding="utf8")
    detail = ""
    js = ""
    if last > EXTENDED:
        detail, js = (
            (HERE / "chain_closeup.inc")
            .read_text(encoding="utf8")
            .split("\n<!-- JavaScript -->\n")
        )
        js = js.rstrip() + "\n"
    template = template.replace("__CLOSEUP__", detail).replace("__SHOW_CLOSEUP__", js)
    for label, value in {
        "COUNT": steps,
        "PAIRS": 2 * steps,
        "LAST": last,
        "UNKNOWN": f"{2282 - steps:,}",
        "LINE": 100 // scale,
        "HALF": scale // 2,
        "FULL": scale,
    }.items():
        template = template.replace("__" + label + "__", str(value))
    assert template.count("__CERTIFIED__") == 1
    return template.replace(
        "__CERTIFIED__", json.dumps(data, separators=(",", ":"), allow_nan=False)
    ).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument(
        "--resumed",
        action="store_true",
        help="include refined 841 and subsequent steps",
    )
    mode.add_argument(
        "--extended", action="store_true", help="include directionally bounded slip"
    )
    args = cli.parse_args()
    file = RESUMED if args.resumed else RANGE if args.extended else OUT
    content = render(LATEST if args.resumed else EXTENDED if args.extended else LAST)
    if args.check:
        if file.read_bytes() != content:
            raise ValueError("changed comparison")
    else:
        with file.open("xb") as f:
            f.write(content)
    print(digest(file))
