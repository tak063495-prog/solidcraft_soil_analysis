"""Re-evaluate the C-02 bounds with certified reference norms from the rotated replay."""

import argparse
import csv

from shift_report import OUT as PREVIOUS
from shift_report import STOP, THRESHOLD, aggregate, assessed_tables, entry, ranges
from slip_axis import (
    FIRST,
    HASHES,
    HEADER,
    LAST,
    ROOT,
    D,
    U,
    V,
    X,
    Y,
    digest,
    load,
    write,
)

SOURCE = ROOT / "axis-7.json"
OUT = ROOT / "reversal.json"


def merge(old, side, rows):
    if len(old) != STOP or len(rows) != LAST - FIRST + 1:
        raise ValueError("wrong number of increments")
    updated = old.copy()
    for i, row in enumerate(rows, FIRST):
        if len(row) != 4 or row[:2] != [side, str(i)]:
            raise ValueError("misaligned reference")
        field, signed = map(int, row[2:])
        if not 0 <= signed <= field:
            raise ValueError("invalid norm floors")
        sq, upper, a, b = old[i - 1]
        updated[i - 1] = sq, upper, max(a, field), max(b, signed)
    return updated


def verdict(q):
    return q is not None and q <= THRESHOLD


def assessed():
    previous, original, prior = assessed_tables()
    if previous != load(PREVIOUS):
        raise ValueError("changed shift comparison")
    source = load(SOURCE)
    path = SOURCE.with_suffix(".csv")
    if (
        source["units_per_metre"] != U
        or source["projection_units_per_metre"] != V
        or source["cells"] != 2 * 4**7
        or source["axes"] != [X, Y, D]
        or source["csv"] != digest(path)
    ):
        raise ValueError("wrong projection settings or CSV")
    with path.open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        if next(reader) != HEADER.split(","):
            raise ValueError("wrong columns")
        rows = list(reader)
    m = LAST - FIRST + 1
    if len(rows) != 2 * m:
        raise ValueError("wrong number of sides")
    source_paths = load(ROOT / "history-8.json")
    report = {
        "previous_sha256": digest(PREVIOUS),
        "source_sha256": digest(SOURCE),
        "absolute_error_upper": None,
        "continuum_equilibrium_certified": False,
        "sides": {},
    }
    records = {}
    tables = {}
    for j, side in enumerate(HASHES):
        old = prior[side]
        new = merge(old, side, rows[j * m : (j + 1) * m])
        tables[side] = new
        data = original[side]
        stamp = source["sides"][side]
        anchors = [i for i, r in enumerate(data) if r[1]]
        if stamp["record"] != source_paths["sides"][side]["records"]["6"] or stamp[
            "probes"
        ] != 72 * sum(FIRST <= i + 1 <= LAST for i in anchors):
            raise ValueError("wrong reference source")
        series = []
        for r, before, after in zip(data, old, new, strict=True):
            if r[4:] != entry(*before) or after[:2] != before[:2]:
                raise ValueError("unexpected numerator")
            series.append([*r[:2], *r[4:], *entry(*after), *before[2:], *after[2:]])
        groups = {"all": range(STOP), "anchors": anchors}
        groups.update(
            {
                f"stage_{k}": [i for i, r in enumerate(data) if r[0] == k]
                for k in range(7)
            }
        )
        summary = {"groups": {}}
        for key, ids in groups.items():
            prev = previous["sides"][side]["groups"][key]
            now = aggregate([new[i] for i in ids])
            for col, quantity in ((2, "field"), (3, "signed")):
                gain = [
                    i + 1
                    for i in ids
                    if not verdict(series[i][col]) and verdict(series[i][col + 2])
                ]
                if (
                    now[quantity + "_bounded"] - prev[quantity + "_bounded"]
                    != len(gain)
                    or now[quantity + "_positive"] < prev[quantity + "_positive"]
                    or (
                        prev[quantity + "_positive"]
                        and now[quantity + "_upper_ppb"] > prev[quantity + "_upper_ppb"]
                    )
                ):
                    raise ValueError("inconsistent counts")
                if key == "all":
                    summary["gains_" + quantity] = ranges(gain)
                    summary["pending_" + quantity] = ranges(
                        [
                            i + 1
                            for i in ids
                            if i >= 829 and not verdict(series[i][col + 2])
                        ]
                    )
                    summary["new_denominators_" + quantity] = ranges(
                        [
                            i + 1
                            for i in ids
                            if series[i][col] is None and series[i][col + 2] is not None
                        ]
                    )
            summary["groups"][key] = now
        report["sides"][side] = summary
        records[side] = series
    return report, records, tables


def compare():
    report, records, _ = assessed()
    return report, records


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report, _ = compare()
    write(report, OUT, args.check)
    for side, row in report["sides"].items():
        print(
            side, row["groups"]["all"], {k: v for k, v in row.items() if k != "groups"}
        )
