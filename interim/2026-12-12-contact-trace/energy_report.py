"""Verify C-02 reload energy improvements against the frozen axis comparison."""

import argparse
import csv
import json

from axis_report import OUT as PRIOR
from axis_report import ROOT, aggregate, assessed, entry, ranges, verdict
from slip_energy import FIRST, HASHES, HEADER, LAST, SHIFT, N, U, digest, load, write

SOURCE = ROOT / "energy-8.json"
OUT = ROOT / "reload.json"
PAGE = ROOT / "reload.html"
TEMPLATE = ROOT.parent / "reload.template.html"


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


def compare():
    base, observed, tables = assessed()
    if base != load(PRIOR):
        raise ValueError("changed axis report")
    meta = load(SOURCE)
    csv_path = SOURCE.with_suffix(".csv")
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
    summary = {
        "prior_sha256": digest(PRIOR),
        "source_sha256": digest(SOURCE),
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
        gains = [i for i, x, y in items if not verdict(x) and verdict(y)]
        pending = [i for i, x, y in items if not verdict(y)]
        groups = {
            "all": range(len(data)),
            "reload": [i for i, r in enumerate(data) if r[0] == 5],
            "anchors": [i for i, r in enumerate(data) if r[1]],
        }
        totals = {}
        for key, indices in groups.items():
            prev = base["sides"][side]["groups"]["stage_5" if key == "reload" else key]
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
        series[side] = items
    return summary, series


def render(report, series):
    if report != load(OUT):
        raise ValueError("different energy report")
    template = TEMPLATE.read_text(encoding="utf8")
    body = json.dumps(series, separators=(",", ":"), allow_nan=False)
    if template.count("@@SERIES@@") != 1 or "<" in body:
        raise ValueError("invalid reload page")
    return template.replace("@@SERIES@@", body).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report, series = compare()
    write(report, OUT, args.check)
    page = render(report, series)
    if args.check:
        if PAGE.read_bytes() != page:
            raise ValueError("changed reload chart")
    else:
        with PAGE.open("xb") as stream:
            stream.write(page)
    for side, s in report["sides"].items():
        print(side, s["groups"]["all"], s["gain"], s["pending_reload"])
