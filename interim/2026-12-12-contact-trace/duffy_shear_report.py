"""Compare certified initial shear intervals across three discrete equilibrium rules."""

import argparse
import csv

from duffy_shear import (
    BASE,
    COLUMNS,
    DEPTHS,
    END,
    HASHES,
    REF,
    ROOT,
    SHEAR,
    digest,
    load,
    metadata,
    require,
    write,
)
from duffy_shear import OUT as SOURCE
from radial_report import (
    FIRST,
    LAST,
    METRICS,
    PARENT,
    THRESHOLD,
    compare,
    entry,
    lower_ratio,
    prior,
    ranges,
    status,
)
from radial_report import OUT as ONSET
from slip_onset_view import relative

OUT = ROOT / "shear-rules.json"
SCALE_DEPTH = max(d for _, _, d in SHEAR)
KEYS = ("P8", *(f"d{n}" for n in DEPTHS))


def intervals(values):
    """Bound ratios using only this pair's squared sums. Never borrow a P8 numerator."""
    result = []
    for a, b, c, d in (values[:4], values[4:]):
        require(0 <= a <= b and 0 < c <= d, "invalid squared range")
        result.append([lower_ratio(a, d), relative(b, c)])
    return result


def normalize(depth, values):
    """Scale additive statistics to one common cell count for the stage."""
    n = 2 * 4**depth
    a, b, c, d, e, f, g, h = values
    require(
        0 <= depth <= SCALE_DEPTH and e <= n * b and g <= n * d,
        "impossible area integral",
    )
    factor = 4 ** (SCALE_DEPTH - depth)
    return [v * factor for v in (a, b, c, d)] + [v * factor**2 for v in (e, f, g, h)]


def consume(reader, parts, side, n, stamps):
    result = []
    scaled = []
    for part, (first, last, depth) in zip(parts, SHEAR, strict=True):
        anchors = sum(s[1] for s in stamps[first - 1 : last])
        require(
            (part["first"], part["last"], part["depth"]) == (first, last, depth)
            and 0 < part["parents"] <= 2 * 4**BASE
            and part["probes"] == 72 * anchors,
            "invalid band coverage",
        )
        for i in range(first, last + 1):
            fields = next(reader, [])
            require(
                len(fields) == 12
                and fields[:4] == [str(n), side, str(i), str(depth)]
                and stamps[i - 1][0] == 1,
                "unexpected shear row",
            )
            values = list(map(int, fields[4:]))
            result.append([i, *intervals(values)])
            scaled.append(normalize(depth, values))
    require(
        [r[0] for r in result] == list(range(FIRST, END + 1)), "incomplete shear ramp"
    )
    return result, scaled


def summary(rows, totals):
    info = {}
    for j, key in enumerate(METRICS, 1):
        labels = {"within": [], "exceeds": [], "unknown": []}
        for row in rows:
            labels[status(*row[j])].append(row[0])
        worst = max(rows, key=lambda row: row[j][1])
        info[key] = {
            "within": len(labels["within"]),
            "exceeds": ranges(labels["exceeds"]),
            "unknown": ranges(labels["unknown"]),
            "largest_upper_step": worst[0],
            "largest_upper_ppb": worst[j][1],
            "stage_ppb": totals[j - 1],
        }
    return info


def baseline(side, previous, old, archive):
    """Retain the verified onset bounds. Later P8 steps have only upper bounds."""
    rows = [[i, *[r[1:] for r in metrics]] for i, *metrics in previous]
    for i in range(LAST + 1, END + 1):
        rows.append([i, *[[0, v] for v in entry(*old[i - 1])]])
    require([r[0] for r in rows] == list(range(FIRST, END + 1)), "different P8 clock")
    stage = archive["sides"][side]["groups"]["shear"]
    stats = summary(rows, [[0, stage[k + "_upper_ppb"]] for k in METRICS])
    for k in METRICS:
        require(
            stats[k]["within"] == stage[k + "_bounded"]
            and not stats[k]["unknown"]
            and stats[k]["exceeds"]
            == archive["sides"][side]["formerly_pending"][k]["exceeds"],
            "changed P8 status",
        )
    return rows, stats


def read_shear(source=SOURCE):
    data = load(source)
    path = source.with_suffix(".csv")
    require(
        data["csv"] == digest(path)
        and {k: v for k, v in data.items() if k not in ("bands", "csv")} == metadata(),
        "changed shear input",
    )
    require(list(data["bands"]) == list(HASHES), "unexpected sides")
    archive, previous = compare()
    require(archive == load(ONSET), "changed P8 archive")
    stamps, old = prior()
    report = {
        "source_sha256": digest(source),
        "p8_sha256": digest(ONSET),
        "reference": f"d{REF}",
        "threshold_ppb": THRESHOLD,
        "range": [FIRST, END],
        "continuum_equilibrium_certified": False,
        "absolute_error_upper": None,
        "sides": {},
    }
    series = {}
    squares = {}
    with path.open(encoding="ascii", newline="") as file:
        reader = csv.reader(file)
        require(next(reader, None) == COLUMNS.split(","), "invalid shear columns")
        for side in HASHES:
            require(
                data["paths"][side][str(REF)]["record"]
                == load(PARENT)["sides"][side]["records"][str(REF)]
                and list(data["bands"][side]) == list(map(str, DEPTHS)),
                "different shear reference",
            )
            side_rows = {}
            info = {}
            squares[side] = {}
            side_rows["P8"], info["P8"] = baseline(
                side, previous[side], old[side], archive
            )
            for n in DEPTHS:
                rows, scaled = consume(
                    reader, data["bands"][side][str(n)], side, n, stamps[side]
                )
                side_rows[f"d{n}"] = rows
                squares[side][n] = scaled
                totals = intervals(list(map(sum, zip(*scaled, strict=True))))
                info[f"d{n}"] = summary(rows, totals)
            series[side] = side_rows
            report["sides"][side] = info
        require(next(reader, None) is None, "extra shear rows")
    return report, series, squares, stamps, old


def assess(source=SOURCE):
    return read_shear(source)[:2]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    report, series = assess()
    write(report, OUT, args.check)
    for side, rules in report["sides"].items():
        for rule, metrics in rules.items():
            print(side, rule, metrics)
