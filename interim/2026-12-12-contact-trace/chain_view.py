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
DETAIL_END = 847
DETAIL_HASH = "b263c237965d5c53e97aac066a80e1cb3d1fe03dd90d5460f86d4f51a997764b"
DETAIL = OUT.with_name("chain-detail.html")
GRAM_END = 849
GRAM_HASH = "29eff5c4eef7c860bd8e76768e03df7ab717fbf31eeb23e40408e56e0b2c12b6"
GRAM = OUT.with_name("chain-gram.html")
DEPTH_END = 851
DEPTH_HASH = "4cb0dcac7d8a7f5fb78e80f872a087e6726f048b71364066e1045b81c7174a81"
DEPTH_FILE = OUT.with_name("chain-depth.html")


def terms(record):
    """Reconstruct the conservative endpoint in integer 10^-18 units."""
    center = record["center_floor"] + 1
    radius = record["radius_upper"]
    history = record.get("history_upper", 0)
    mixed = mixed_terms(record)
    if not (
        min(center, radius) > 0
        and history >= 0
        and center + radius + history == (mixed[0] if mixed else record["upper"])
        and max(0, center - 1 - radius - history) == record["lower"]
    ):
        raise ValueError("invalid residual terms")
    return [center, radius, history]


def mixed_terms(a):
    keys = ("sum_upper", "patch_mixed_upper", "mixed_upper")
    if not any(k in a for k in keys):
        return None
    if (
        not all(type(a.get(k)) is int and 0 <= a[k] < 2**53 for k in keys)
        or a["mixed_upper"] > a["patch_mixed_upper"]
        or a["upper"] != min(a["sum_upper"], a["mixed_upper"])
    ):
        raise ValueError("invalid cross terms")
    return [a[k] for k in keys]


def projections(a):
    four, five = a["gram4_radius_upper"], a["gram5_radius_upper"]
    if not (
        type(four) is int
        and type(five) is int
        and 0 < four <= a["patch_radius_upper"]
        and 0 < five < 2**53
        and min(four, five) == a["radius_upper"]
        and (a["depth"], a["last"]) == (13, 18)
    ):
        raise ValueError("invalid depth comparison")
    return [four, five]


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
            if step in (841, 846):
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
                source = data.setdefault("initial", {})
                if last > LATEST:
                    source = source.setdefault(str(step), {})
                source[side] = [a["lower"], a["upper"]]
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
            if last > LATEST:
                data["steps"][-1]["terms"] = terms(row["after"])
                if "global_radius_upper" in row["after"]:
                    former = row["after"]["global_radius_upper"]
                    if not row["after"]["radius_upper"] <= former < 2**53:
                        raise ValueError("invalid previous integration radius")
                    data["steps"][-1]["former"] = former
                if step >= GRAM_END:
                    a = row["after"]
                    if (
                        report.get("patch_projection") != "gram_product"
                        or not 0
                        < a["radius_upper"]
                        <= a["patch_radius_upper"]
                        <= a["global_radius_upper"]
                    ):
                        raise ValueError("inconsistent Gram projection")
                    data["steps"][-1]["patch"] = a["patch_radius_upper"]
                    if step >= 850:
                        if report.get("final_projection_depths") != [4, 5]:
                            raise ValueError("unexpected comparison depths")
                        data["steps"][-1]["depths"] = projections(a)
                    cross = mixed_terms(a)
                    if (step >= 852) != (cross is not None):
                        raise ValueError("unexpected cross terms")
                    if cross:
                        data["steps"][-1]["cross"] = cross
    return data


def render(last=LAST):
    verified = {DETAIL_END: DETAIL_HASH, GRAM_END: GRAM_HASH, DEPTH_END: DEPTH_HASH}
    if last > LATEST and (
        last not in verified or digest(output(last)) != verified[last]
    ):
        raise ValueError("unverified final report")
    data = payload(last)
    steps = last - STEP + 1
    scale = 20 if last == LAST else 50 if last == EXTENDED else 100
    if last > LATEST:
        scale = 200
    if any(
        row[field][1] > scale * LIMIT * ATTO
        for row in data["steps"]
        for field in ("saved", "before", "after")
    ):
        raise ValueError("force beyond chart scale")
    template = (HERE / "chain_view.html").read_text(encoding="utf8")
    html = ""
    style = ""
    chart = ""
    detail = ""
    js = ""
    if last > EXTENDED:
        detail, js = (
            (HERE / "chain_closeup.inc")
            .read_text(encoding="utf8")
            .split("\n<!-- JavaScript -->\n")
        )
        js = js.rstrip() + "\n"
    if last > LATEST:
        style, html, chart = (
            (HERE / "chain_detail.inc")
            .read_text(encoding="utf8")
            .split("\n<!-- split -->\n")
        )
        js += " updateTerms(r);\n"
        if last >= GRAM_END:
            style = style.replace(
                "grid-template-rows:repeat(9,",
                f"grid-template-rows:repeat({(steps + 1) // 2},",
            )
            html = html.replace(
                '<p id="previousBound"></p>',
                '<p id="previousBound"></p><p class="sub" id="projectionNote"></p>',
            )
            chart = chart.replace(
                "previous_quadrature_hi_1e-18'",
                "previous_quadrature_hi_1e-18,patch_quadrature_hi_1e-18'",
            ).replace("r.former??''", "r.former??'',r.patch??''")
            js += " showProjection(r);\n"
            chart += "\n" + (HERE / "chain_projection.inc").read_text(encoding="utf8")
        if last >= DEPTH_END:
            extra, panel, controls = (
                (HERE / "chain_depth.inc")
                .read_text(encoding="utf8")
                .split("\n<!-- split -->\n")
            )
            style += "\n" + extra
            html = html.replace(
                '<p class="sub" id="projectionNote"></p>',
                '<p class="sub" id="projectionNote"></p>' + panel,
            ).replace(
                '<button id="flip">',
                '<button id="depthStart">850 の内積を比較</button><button id="depthLatest">最新の増分へ</button><button id="flip">',
            )
            chart = chart.replace(
                "patch_quadrature_hi_1e-18'",
                "patch_quadrature_hi_1e-18,depth4_hi_1e-18,depth5_hi_1e-18,sum_hi_1e-18,patch_mixed_hi_1e-18,mixed_hi_1e-18'",
            ).replace(
                "r.patch??''",
                "r.patch??'',...(r.depths||['','']),...(r.cross||['','',''])",
            )
            chart = chart.replace("合計 ", "判定上限 ") + "\n" + controls
            js += " showDepths(r);\n"
    expanded = last > LATEST
    js = (
        js.replace("__RESTART__", "data.initial[step]" if expanded else "step===841")
        .replace(
            "__EARLIER__",
            "data.initial[step][r.side]" if expanded else "data.initial[r.side]",
        )
        .replace(
            "__WHY__",
            "restartNote(step)"
            if expanded
            else "'最初の 3 回の補正では区間が基準をまたぐため判定保留。さらに 3 回補正すると上限が基準を下回りました。節点の図と CSV は追加補正後の値です。'",
        )
    )
    template = (
        template.replace("__CHART_STYLE__", style)
        .replace("__CHART__", html)
        .replace("__CHART_JS__", chart)
    )
    template = template.replace("__CLOSEUP__", detail).replace("__SHOW_CLOSEUP__", js)
    for label, value in {
        "COUNT": steps,
        "PAIRS": 2 * steps,
        "LAST": last,
        "UNKNOWN": f"{2282 - steps:,}",
        "LINE": f"{100 / scale:g}",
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
        "--depth",
        action="store_true",
        help="include 850 and 851 projection comparisons",
    )
    mode.add_argument(
        "--gram",
        action="store_true",
        help="include step 849 and the patch inner-product bound",
    )
    mode.add_argument(
        "--detail",
        action="store_true",
        help="include both restarts and the residual terms",
    )
    mode.add_argument(
        "--resumed",
        action="store_true",
        help="include refined 841 and subsequent steps",
    )
    mode.add_argument(
        "--extended", action="store_true", help="include directionally bounded slip"
    )
    args = cli.parse_args()
    file, last = (
        (DEPTH_FILE, DEPTH_END)
        if args.depth
        else (GRAM, GRAM_END)
        if args.gram
        else (DETAIL, DETAIL_END)
        if args.detail
        else (RESUMED, LATEST)
        if args.resumed
        else (RANGE, EXTENDED)
        if args.extended
        else (OUT, LAST)
    )
    content = render(last)
    if args.check:
        if file.read_bytes() != content:
            raise ValueError("changed comparison")
    else:
        with file.open("xb") as f:
            f.write(content)
    print(digest(file))
