"""Combine the moving-frame intervals with the frozen C-02 trial 1.9 history."""

import argparse
import csv
import json
import math

from axis_report import aggregate, assessed, entry, ranges
from energy_report import WIDE, WIDE_OUT, read_rows, replace
from radial_integrals import (
    BANDS,
    BASE,
    FIRST,
    HASHES,
    HEADER,
    LAST,
    PARENT,
    ROOT,
    D,
    U,
    X,
    Y,
    digest,
    load,
    require,
    write,
)
from radial_integrals import OUT as SOURCE
from slip_combined import N
from slip_onset_view import THRESHOLD

OUT = ROOT / "onset.json"
PAGE = ROOT / "onset.html"
TEMPLATE = ROOT.parent / "onset.template.html"
METRICS = ("field", "signed")


def prior():
    """Reconstruct the same numerator, denominator, clock and reload coverage."""
    _, samples, old = assessed()
    expected = load(WIDE_OUT)
    require(expected["source_sha256"] == digest(WIDE), "changed reload input")
    _, rows = read_rows(WIDE)
    for side in HASHES:
        old[side], _ = replace(
            [r for r in rows if r[0] == side], side, old[side], samples[side]
        )
        for group, record in expected["sides"][side]["groups"].items():
            selected = [
                row
                for row, obs in zip(old[side], samples[side], strict=True)
                if group == "all"
                or (group == "reload" and obs[0] == 5)
                or (group == "anchors" and obs[1])
            ]
            require(aggregate(selected) == record, "changed trial 1.9 aggregate")
    return samples, old


def inputs(samples):
    meta = load(SOURCE)
    path = SOURCE.with_suffix(".csv")
    require(
        meta["source"] == digest(PARENT)
        and meta["units_per_metre"] == U
        and meta["axes"] == [X, Y, D]
        and meta["coarse_depth"] == BASE
        and meta["csv"] == digest(path),
        "wrong radial input",
    )
    with path.open(encoding="ascii", newline="") as f:
        rows = csv.reader(f)
        require(next(rows) == HEADER.split(","), "wrong integral columns")
        result = {}
        for side in HASHES:
            info = meta["sides"][side]
            require(
                info["records"] == load(PARENT)["sides"][side]["records"],
                "wrong trajectory",
            )
            result[side] = {}
            for band, (first, last, depth) in zip(info["bands"], BANDS, strict=True):
                require(
                    (band["first"], band["last"], band["depth"]) == (first, last, depth)
                    and 0 < band["parents"] <= 2 * 4**BASE
                    and band["probes"]
                    == 72 * sum(r[1] for r in samples[side][first - 1 : last]),
                    "incorrect band or probes",
                )
                for i in range(first, last + 1):
                    fields = next(rows, [])
                    require(
                        len(fields) == 11
                        and fields[:3] == [side, str(i), str(depth)]
                        and samples[side][i - 1][0] == 1,
                        "wrong shear row",
                    )
                    result[side][i] = (depth, *map(int, fields[3:]))
            require(
                list(result[side]) == list(range(FIRST, LAST + 1)),
                "incomplete intervals",
            )
        require(next(rows, None) is None, "extra shear rows")
    return result


def upper_root(v):
    r = math.isqrt(v)
    return r + int(r * r < v)


def lower_ratio(p, q):
    # Verify the strict decision before display rounding. A lower bound exactly
    # equal to the limit cannot certify an excess.
    require(0 <= p and q > 0, "invalid lower ratio")
    v = math.isqrt((p * 10**18) // q)
    require((v > THRESHOLD) == (p * 10**6 > q), "display precision too coarse")
    return v


def tighten(old, row):
    """Use exact outward rescaling to the common d8 sums in the prior audit."""
    depth, a, b, c, d, e, f, g, h = row
    n = 2 * 4**depth
    require(
        0 <= a <= b
        and 0 <= c <= d
        and 0 <= e <= f
        and 0 <= g <= h
        and e <= n * b
        and g <= n * d,
        "inconsistent squared bounds",
    )
    sq, total, field, signed = old
    # Sum of squares is scaled by N/n, the norm of an integral by N/n too.
    # The upper bound on the signed norm can also use the L2 bound (unit area).
    sq = min(sq, (b * N + n - 1) // n)
    total = min(total, (upper_root(f * N * N) + n - 1) // n, upper_root(sq * N))
    signed = max(signed, math.isqrt(g) // n)
    field = max(field, math.isqrt(c // n), signed)
    require(
        sq * n >= a * N
        and total**2 * n * n >= e * N * N
        and field**2 * n <= d
        and signed**2 * n * n <= h,
        "empty intersection with prior bounds",
    )
    updated = (sq, total, field, signed)
    before, after = entry(*old), entry(*updated)
    lows = (lower_ratio(a, d), lower_ratio(e, h))
    require(
        all(0 <= v <= u <= w for v, u, w in zip(lows, after, before, strict=True)),
        "crossed relative bounds",
    )
    return updated, [list(t) for t in zip(before, lows, after, strict=True)]


def status(lower, upper):
    require(0 <= lower <= upper, "crossed bounds")
    if upper <= THRESHOLD:
        return "within"
    return "exceeds" if lower > THRESHOLD else "unknown"


def compare():
    samples, old = prior()
    bounds = inputs(samples)
    report = {
        "source_sha256": digest(SOURCE),
        "previous_sha256": digest(WIDE_OUT),
        "continuum_equilibrium_certified": False,
        "absolute_error_upper": None,
        "sides": {},
    }
    series = {}
    for side in HASHES:
        values = old[side].copy()
        rows = []
        for i, integrals in bounds[side].items():
            values[i - 1], intervals = tighten(values[i - 1], integrals)
            rows.append([i, *intervals])
        series[side] = rows
        stamps = samples[side]
        groups = {
            "all": range(len(stamps)),
            "shear": [i for i, r in enumerate(stamps) if r[0] == 1],
            "anchors": [i for i, r in enumerate(stamps) if r[1]],
        }
        totals = {
            name: aggregate([values[i] for i in ids]) for name, ids in groups.items()
        }
        details = {}
        for j, metric in enumerate(METRICS, 1):
            labels = {"within": [], "exceeds": [], "unknown": []}
            for i, *both in rows:
                prev, lo, hi = both[j - 1]
                if prev > THRESHOLD:
                    labels[status(lo, hi)].append(i)
            prior_total = aggregate(old[side])
            require(
                prior_total[metric + "_positive"] - prior_total[metric + "_bounded"]
                == sum(map(len, labels.values()))
                and prior_total[metric + "_bounded"] + len(labels["within"])
                == totals["all"][metric + "_bounded"],
                "missing unverified increments",
            )
            details[metric] = {tag: ranges(items) for tag, items in labels.items()}
        report["sides"][side] = {"groups": totals, "formerly_pending": details}
    return report, series


def render(report, series):
    require(report == load(OUT), "changed onset results")
    template = TEMPLATE.read_text(encoding="utf8")
    content = {
        side: {"rows": rows, "all": report["sides"][side]["groups"]["all"]}
        for side, rows in series.items()
    }
    data = json.dumps(content, allow_nan=False, separators=(",", ":"))
    require(template.count("@@DATA@@") == 1 and "<" not in data, "bad onset template")
    return template.replace("@@DATA@@", data).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report, series = compare()
    write(report, OUT, args.check)
    html = render(report, series)
    if args.check:
        require(PAGE.read_bytes() == html, "changed onset chart")
    else:
        with PAGE.open("xb") as f:
            f.write(html)
    for side, info in report["sides"].items():
        print(side, info["groups"]["all"], info["formerly_pending"])
