"""Evaluate the same two slip metrics for P8, d4 and d5 relative to d6."""

import argparse
import csv

from duffy_history import (
    COLUMNS,
    DEPTH,
    HASHES,
    PREFIX,
    REF,
    ROOT,
    STEPS,
    metadata,
    require,
    write,
)
from duffy_history import OUT as SOURCE
from duffy_shear import END, digest, load
from duffy_shear_report import (
    FIRST,
    KEYS,
    METRICS,
    ONSET,
    SCALE_DEPTH,
    THRESHOLD,
    ranges,
    read_shear,
    relative,
    status,
)
from duffy_shear_report import OUT as SHEAR
from slip_combined import N

OUT = ROOT / "history-rules.json"
AREA = 2 * 4**SCALE_DEPTH
CELLS = 2 * 4**DEPTH
STAGES = (512, 512, 512, 512, 1024, 572, 512)


def quantities(sq, total, field, signed, cells):
    """Return four additive terms with common equal-cell normalizations."""
    require(
        AREA % cells == 0 and min(sq, total, field, signed) >= 0,
        "invalid history scale",
    )
    factor = AREA // cells
    return sq * factor, field**2 * AREA, (total * factor) ** 2, (signed * AREA) ** 2


def upper(values):
    a, b, c, d = values
    require(b > 0 and d > 0, "undefined reference after sticking")
    return [relative(a, b), relative(c, d)]


def check_clock(stamps):
    require(
        [r[0] for r in stamps]
        == [s for s, count in enumerate(STAGES) for _ in range(count)]
        and sum(r[1] for r in stamps) == 448,
        "different load clock",
    )
    groups = {
        "all": range(1, STEPS + 1),
        "anchors": [i for i, r in enumerate(stamps, 1) if r[1]],
    }
    start = 1
    for stage, count in enumerate(STAGES):
        groups[str(stage)] = range(start, start + count)
        start += count
    return groups


def balanced(reader, n, side, stamps, old, scaled):
    terms = []
    uncertain = []
    for i, (stamp, previous) in enumerate(zip(stamps, old, strict=True), 1):
        fields = next(reader, [])
        require(
            len(fields) == 8
            and fields[:5]
            == [str(n), side, str(i), str(int(stamp[0])), str(int(stamp[1]))],
            "misaligned history",
        )
        sq, total, ambiguous = map(int, fields[5:])
        require(
            0 <= sq <= total**2 <= CELLS * sq
            and total >= 0
            and 0 <= ambiguous <= CELLS,
            "invalid spatial sums",
        )
        if ambiguous:
            uncertain.append([i, ambiguous])
        # The last two entries depend on d6 alone. No P8 numerator enters
        # either a stepwise comparison or an accumulated balanced result.
        field, signed = previous[2:]
        row = quantities(sq, total, field, signed, CELLS)
        if i <= PREFIX:
            require(not any(row) and not ambiguous, "slip during sticking prefix")
        elif i <= END:
            a, b, c, d, e, f, g, h = scaled[i - FIRST]
            require(
                a <= row[0] and e <= row[2] and row[1] <= d and row[3] <= h,
                "disjoint shear and history enclosures",
            )
            # Use the audited two-sided shear enclosures unchanged.
            row = b, c, f, g
        terms.append(row)
    require(len(terms) == STEPS, "incomplete history")
    return terms, uncertain


def table(initial, terms):
    rows = list(initial)
    require(
        [r[0] for r in rows] == list(range(FIRST, END + 1)), "unexpected initial range"
    )
    for i in range(END + 1, STEPS + 1):
        rows.append([i, *[[0, v] for v in upper(terms[i - 1])]])
    return rows


def summarize(indices, rows, terms, stored=None):
    selected = [rows[i - FIRST] for i in indices if i >= FIRST]
    result = {"steps": len(indices), "defined": len(selected)}
    if not selected:
        return result
    if stored is not None:
        require(stored["steps"] == len(indices), "wrong P8 group")
        limits = [stored[k + "_upper_ppb"] for k in METRICS]
    else:
        limits = upper(tuple(sum(terms[i - 1][j] for i in indices) for j in range(4)))
    for j, key in enumerate(METRICS, 1):
        labels = {"within": [], "exceeds": [], "unknown": []}
        for row in selected:
            labels[status(*row[j])].append(row[0])
        peak = max(selected, key=lambda row: row[j][1])
        result[key] = {
            "within": len(labels["within"]),
            "exceeds": ranges(labels["exceeds"]),
            "unknown": ranges(labels["unknown"]),
            "largest_upper_step": peak[0],
            "largest_upper_ppb": peak[j][1],
            "upper_ppb": limits[j - 1],
        }
        if stored is not None:
            require(
                len(selected) == stored[key + "_positive"]
                and len(labels["within"]) == stored[key + "_bounded"]
                and not labels["unknown"],
                "changed P8 verdicts",
            )
    return result


def compare_history(source=SOURCE, *, collect=None):
    data = load(source)
    path = source.with_suffix(".csv")
    require(data == {**metadata(), "csv": digest(path)}, "different history archive")
    shear, initial, squares, stamps, original = read_shear()
    require(shear == load(SHEAR), "changed shear comparison")
    archive = load(ONSET)
    report = {
        "source_sha256": digest(source),
        "shear_sha256": digest(SHEAR),
        "p8_sha256": digest(ONSET),
        "reference": f"d{REF}",
        "threshold_ppb": THRESHOLD,
        "zero_prefix": PREFIX,
        "stage_counts": list(STAGES),
        "continuum_equilibrium_certified": False,
        "absolute_error_upper": None,
        "sides": {},
    }
    series = {}
    with path.open(encoding="ascii", newline="") as file:
        reader = csv.reader(file)
        require(next(reader, None) == COLUMNS.split(","), "unexpected history columns")
        for side in HASHES:
            groups = check_clock(stamps[side])
            frozen = archive["sides"][side]["groups"]
            old = original[side]
            series[side] = {}
            report["sides"][side] = {}
            for key in KEYS:
                if key == "P8":
                    # Entries up to 921 were tightened separately. Use the
                    # published group bounds for any group containing them.
                    stored = {
                        "all": frozen["all"],
                        "anchors": frozen["anchors"],
                        "1": frozen["shear"],
                    }
                    terms = [quantities(*row, N) for row in old]
                    uncertain = None
                else:
                    stored = {}
                    n = int(key[1:])
                    terms, uncertain = balanced(
                        reader, n, side, stamps[side], old, squares[side][n]
                    )
                rows = table(initial[side][key], terms)
                if collect is not None and key != "P8":
                    # Preserve the exact common-area sums for absolute comparisons.
                    collect(side, key, tuple(terms), AREA)
                series[side][key] = rows
                totals = {
                    name: summarize(ids, rows, terms, stored.get(name))
                    for name, ids in groups.items()
                }
                for metric in METRICS:
                    require(
                        totals["1"][metric]["upper_ppb"]
                        == shear["sides"][side][key][metric]["stage_ppb"][1],
                        "changed shear aggregate",
                    )
                report["sides"][side][key] = {
                    "ambiguous_cells": uncertain,
                    "groups": totals,
                }
        require(next(reader, None) is None, "extra history row")
    return report, series


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report, _ = compare_history()
    write(report, OUT, args.check)
    for side, rules in report["sides"].items():
        for key, info in rules.items():
            print(side, key, info["groups"]["all"])
