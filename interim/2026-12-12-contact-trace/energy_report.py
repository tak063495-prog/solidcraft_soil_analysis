"""Verify C-02 reload energy improvements against the frozen axis comparison."""

import argparse
import csv
import json

from axis_report import OUT as PRIOR
from axis_report import ROOT, aggregate, assessed, entry, ranges, verdict
from slip_energy import (
    EXTRA,
    FIRST,
    HASHES,
    HEADER,
    HOT,
    LAST,
    LOCAL,
    QUARTER,
    SHIFT,
    N,
    U,
    digest,
    load,
    write,
)

SOURCE = ROOT / "energy-8.json"
OUT = ROOT / "reload.json"
PAGE = ROOT / "reload.html"
TEMPLATE = ROOT.parent / "reload.template.html"
LOCAL_OUT = ROOT / "reload-local.json"
LOCAL_PAGE = ROOT / "reload-local.html"
WIDE = ROOT / "energy-quarter.json"
WIDE_OUT = ROOT / "reload-quarter.json"
WIDE_PAGE = ROOT / "reload-quarter.html"


def targets(refine, quarter):
    if quarter:
        return WIDE_OUT, WIDE_PAGE
    return (LOCAL_OUT, LOCAL_PAGE) if refine else (OUT, PAGE)


def options(parser):
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--refine", action="store_true")
    mode.add_argument("--quarter", action="store_true")


def replace(rows, side, old, stamps):
    if len(rows) != LAST - FIRST + 1:
        raise ValueError("wrong reload length")
    updated = old.copy()
    series = []
    for i, fields in enumerate(rows, FIRST):
        if len(fields) != 3 or fields[:2] != [side, str(i)] or stamps[i - 1][0] != 5:
            raise ValueError("wrong reload increment")
        sq = int(fields[2])
        a, b, c, d = old[i - 1]
        if sq < 0 or c <= 0 or d <= 0:
            raise ValueError("invalid reload bounds")
        # The signed bound can always use the spatial one on unit area,
        # but retain its prior evaluation to isolate the field improvement.
        updated[i - 1] = (min(a, sq), b, c, d)
        before = entry(*old[i - 1])[0]
        after = entry(*updated[i - 1])[0]
        if before != stamps[i - 1][4] or after > before:
            raise ValueError("inconsistent old bounds")
        series.append([i, before, after])
    return updated, series


def read_rows(source):
    meta = load(source)
    csv_path = source.with_suffix(".csv")
    if (
        meta["cells"] != N
        or meta["units_per_metre"] != U
        or meta["source"] != digest(SHIFT)
        or meta["csv"] != digest(csv_path)
    ):
        raise ValueError("wrong energy input")
    with csv_path.open(encoding="ascii", newline="") as stream:
        reader = csv.reader(stream)
        if next(reader) != HEADER.split(","):
            raise ValueError("wrong energy columns")
        rows = list(reader)
    width = LAST - FIRST + 1
    if len(rows) != 2 * width:
        raise ValueError("incomplete energy comparison")
    return meta, rows


def compare(refine=False, quarter=False):
    base, observed, tables = assessed()
    if base != load(PRIOR):
        raise ValueError("changed axis report")
    source = WIDE if quarter else LOCAL if refine else SOURCE
    parent, prev_report, cells = (
        (LOCAL, LOCAL_OUT, QUARTER) if quarter else (SOURCE, OUT, HOT)
    )
    meta, rows = read_rows(source)
    width = LAST - FIRST + 1
    if refine or quarter:
        old_meta, original = read_rows(parent)
        if meta["sides"] != old_meta["sides"] or meta["refinement"] != {
            "parent": digest(parent),
            "cells": cells,
            "levels": EXTRA,
        }:
            raise ValueError("wrong refinement or different displacement coverage")
        for before, after in zip(original, rows, strict=True):
            if before[:2] != after[:2] or int(before[2]) < int(after[2]):
                raise ValueError("increased square sum or changed step")
        base = load(prev_report)
        if base["source_sha256"] != digest(parent) or base["prior_sha256"] != digest(
            OUT if quarter else PRIOR
        ):
            raise ValueError("changed previous bounds")
    summary = {
        "prior_sha256": digest(prev_report if refine or quarter else PRIOR),
        "source_sha256": digest(source),
        "continuum_equilibrium_certified": False,
        "absolute_error_upper": None,
        "sides": {},
    }
    series = {}
    for j, side in enumerate(HASHES):
        data = observed[side]
        stamp = meta["sides"][side]
        if stamp["records"] != load(SHIFT)["sides"][side]["records"] or stamp[
            "probes"
        ] != 72 * sum(r[1] for r in data[FIRST - 1 : LAST]):
            raise ValueError("wrong displacement coverage")
        updated, items = replace(
            rows[j * width : (j + 1) * width], side, tables[side], data
        )
        if refine or quarter:
            _, prior = replace(
                original[j * width : (j + 1) * width], side, tables[side], data
            )
            items = [
                [i, prev, new]
                for (i, _, prev), (_, _, new) in zip(prior, items, strict=True)
            ]
        gains = [i for i, x, y in items if not verdict(x) and verdict(y)]
        pending = [i for i, x, y in items if not verdict(y)]
        groups = {
            "all": range(len(data)),
            "reload": [i for i, r in enumerate(data) if r[0] == 5],
            "anchors": [i for i, r in enumerate(data) if r[1]],
        }
        totals = {}
        for key, indices in groups.items():
            prev = base["sides"][side]["groups"][
                "stage_5" if key == "reload" and not (refine or quarter) else key
            ]
            now = aggregate([updated[i] for i in indices])
            if (
                now["field_bounded"] - prev["field_bounded"]
                != sum(i - 1 in indices for i in gains)
                or now["field_upper_ppb"] > prev["field_upper_ppb"]
                or any(
                    now[k] != v
                    for k, v in prev.items()
                    if k not in {"field_bounded", "field_upper_ppb", "field_pass"}
                )
            ):
                raise ValueError("wrong energy gain")
            totals[key] = now
        if (
            len(pending)
            != totals["reload"]["steps"] - totals["reload"]["field_bounded"]
        ):
            raise ValueError("missing pending interval")
        summary["sides"][side] = {
            "groups": totals,
            "gain": ranges(gains),
            "pending_reload": ranges(pending),
        }
        if quarter:
            rows_by_id = {i: (a, b) for i, a, b in items}
            items = []
            residual = []
            for i, values in enumerate(updated, 1):
                q = entry(*values)[0]
                if q is not None and not verdict(q):
                    residual.append(i)
                if data[i - 1][0] == 5:
                    a, b = rows_by_id.get(i, (q, q))
                    if b != q or q is None:
                        raise ValueError("missing reload bound")
                    items.append([i, a, b])
            if [i for i, _, _ in items] != list(range(3073, 3645)):
                raise ValueError("unexpected reload coverage")
            worst = max(items, key=lambda row: row[2])
            summary["sides"][side].update(
                peak_reload={"step": worst[0], "field_upper_ppb": worst[2]},
                pending_all=ranges(residual),
            )
        series[side] = items
    return summary, series


def render(report, series, refine=False, quarter=False):
    result, page = targets(refine, quarter)
    if report != load(result):
        raise ValueError("different energy report")
    template = TEMPLATE.read_text(encoding="utf8")
    if quarter:
        for steps in series.values():
            if len(steps) != 572 or not all(
                (700000 if FIRST <= i <= LAST else 0) <= b <= a <= 1100000
                for i, a, b in steps
            ):
                raise ValueError("bounds outside plot")
        head, _ = template.split("<main>")
        template = head + TEMPLATE.with_name("reload_quarter.template.html").read_text(
            encoding="utf8"
        )
    template = template.replace(
        "@@HEADING@@", "再載荷中の滑り場の差" + ("　局所細分" if refine else "")
    )
    template = template.replace(
        "@@METHOD@@",
        "増分 2,013 で上限が大きい 2,048 枚の三角形を選び、各 16 枚に分けて開離から計算し直しました。従来の線は試用版 1.7 に収録した上限です。"
        if refine
        else "再接触後に差がどれだけ蓄積するかを面上の多項式で追い、各三角形の平均を計算しました。",
    )
    template = template.replace("@@FILE@@", f"c02-{page.stem}.csv")
    body = json.dumps(series, separators=(",", ":"), allow_nan=False)
    if template.count("@@SERIES@@") != 1 or "<" in body:
        raise ValueError("invalid reload page")
    return template.replace("@@SERIES@@", body).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    options(cli)
    args = cli.parse_args()
    report, series = compare(args.refine, args.quarter)
    result, target = targets(args.refine, args.quarter)
    write(report, result, args.check)
    page = render(report, series, args.refine, args.quarter)
    if args.check:
        if target.read_bytes() != page:
            raise ValueError("changed reload chart")
    else:
        with target.open("xb") as stream:
            stream.write(page)
    for side, s in report["sides"].items():
        print(side, s["groups"]["all"], s["gain"], s["pending_reload"])
