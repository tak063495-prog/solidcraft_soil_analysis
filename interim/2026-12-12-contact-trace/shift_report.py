"""Intersect signed reclosure bounds with the retained C-02 disk and shear audits."""

import argparse
import csv
from itertools import groupby

from slip_combined import OUT as BASE
from slip_combined import N, aggregate, archive, history
from slip_onset_view import THRESHOLD, entry
from slip_shift import HASHES, HEADER, OPEN, ROOT, STOP, U, digest, load, write

SOURCE = ROOT / "shift-8.json"
OUT = ROOT / "reclosure.json"


def merge(old, side, rows):
    if len(old) != STOP or len(rows) != STOP - OPEN + 1:
        raise ValueError("incomplete comparison")
    selected = old.copy()
    better = [0, 0]
    ambiguous = 0
    for i, row in enumerate(rows, OPEN):
        if len(row) != 5 or row[:2] != [side, str(i)]:
            raise ValueError("misaligned row")
        square, total, count = map(int, row[2:])
        if min(square, total, count) < 0 or count > N or total * total > N * square:
            raise ValueError("invalid signed enclosure")
        ambiguous += count
        a, b, c, d = old[i - 1]
        better[0] += int(square < a)
        better[1] += int(total < b)
        selected[i - 1] = (min(a, square), min(b, total), c, d)
    return selected, {
        "smaller_field": better[0],
        "smaller_signed": better[1],
        "ambiguous_cells": ambiguous,
    }


def ranges(ids):
    values = []
    for _, run in groupby(enumerate(ids), key=lambda pair: pair[1] - pair[0]):
        steps = [s for i, s in run]
        values.append([steps[0], steps[-1]])
    return values


def improvements(seq, index):
    return [
        i
        for i, row in enumerate(seq, 1)
        if row[index] is not None
        and row[index] > THRESHOLD
        and row[index + 2] <= THRESHOLD
    ]


def assessed_tables():
    previous, tables = history()
    if previous != load(BASE):
        raise ValueError("different prior assessment")
    _, labels = archive([8])["8"]
    meta = load(SOURCE)
    path = SOURCE.with_suffix(".csv")
    if (
        meta["units_per_metre"] != U
        or meta["cells"] != N
        or meta["depth"] != 8
        or meta["csv"] != digest(path)
    ):
        raise ValueError("different shift rule")
    with path.open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        if next(reader) != HEADER.split(","):
            raise ValueError("wrong shift header")
        data = list(reader)
    length = STOP - OPEN + 1
    if len(data) != 2 * length:
        raise ValueError("incomplete signs")
    source = load(ROOT / "history-8.json")
    summary = {
        "previous_sha256": digest(BASE),
        "source_sha256": digest(SOURCE),
        "absolute_error_upper": None,
        "continuum_equilibrium_certified": False,
        "sides": {},
    }
    charts = {}
    merged = {}
    for j, side in enumerate(HASHES):
        old = tables[side]
        new, stats = merge(old, side, data[j * length : (j + 1) * length])
        merged[side] = new
        series = []
        for line, before, after in zip(labels[side], old, new, strict=True):
            fields = line.split(",")
            series.append(
                [int(fields[2]), int(fields[3]), *entry(*before), *entry(*after)]
            )
        anchors = [i for i, row in enumerate(series) if row[1]]
        stamp = meta["sides"][side]
        if (
            stamp["records"] != source["sides"][side]["records"]
            or stamp["open_windows"] != 2
            or stamp["probes"] != 72 * sum(i >= OPEN - 1 for i in anchors)
        ):
            raise ValueError("unexpected paths or coverage")
        masks = {"all": range(STOP), "anchors": anchors}
        masks.update(
            {
                f"stage_{k}": [i for i, r in enumerate(series) if r[0] == k]
                for k in range(7)
            }
        )
        scores = {}
        for name, ids in masks.items():
            before = previous["sides"][side][name]["combined"]
            current = aggregate([new[i] for i in ids])
            for col, key in ((2, "field"), (3, "signed")):
                wins = improvements(series, col)
                if (
                    current[key + "_bounded"] - before[key + "_bounded"]
                    != sum(s - 1 in ids for s in wins)
                    or current[key + "_positive"] != before[key + "_positive"]
                ):
                    raise ValueError("inconsistent count")
                if (
                    before[key + "_positive"]
                    and current[key + "_upper_ppb"] > before[key + "_upper_ppb"]
                ):
                    raise ValueError("increased bound")
            scores[name] = current
        summary["sides"][side] = {
            **stats,
            "gains_field": ranges(improvements(series, 2)),
            "gains_signed": ranges(improvements(series, 3)),
            "groups": scores,
        }
        charts[side] = series
    return summary, charts, merged


def compare():
    summary, charts, _ = assessed_tables()
    return summary, charts


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report, _ = compare()
    write(report, OUT, args.check)
    for key, row in report["sides"].items():
        print(key, row["groups"]["all"], row["gains_field"], row["gains_signed"])
