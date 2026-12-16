"""Rebuild the C-02 comparison from certified squared sums, without a new solve."""

import argparse
import gzip
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-12-contact-trace"))
import duffy_history_report as hist
from duffy_history import U

# Integer femtometres preserve the direction of rounding even for first slip.
FM = 10**15
SMALL = 1000 * 10**6  # 1 micrometre
LIMIT = 10**6  # 1 nanometre
REL = 10**6  # parts per billion


def bound(diff, ref, cells):
    """Absolute upper bound and reference lower bound in fm, plus relative ppb."""
    if min(diff, ref) < 0 or cells <= 0 or ref == 0:
        raise ValueError("invalid nonzero slip comparison")

    def root(x, y):
        return math.isqrt((x - 1) // y) + 1 if x else 0

    denom = cells * U**2
    error = root(diff * FM**2, denom)
    low = math.isqrt(ref * FM**2 // denom)
    ratio = root(diff * 10**18, ref)
    if max(error, low, ratio) > 2**53 - 1:
        raise ValueError("unsafe browser integer")
    return [ratio, error, low]


def verdict(row):
    ratio, absolute, lower = row
    return ratio <= REL and (lower >= SMALL or absolute <= LIMIT)


def collect(side, key, terms, area):
    if len(terms) != 4156 or any(any(x) for x in terms[:829]):
        raise ValueError("nonzero sticking prefix or missing rows")
    return [[bound(a, b, area), bound(c, d, area**2)] for a, b, c, d in terms[829:]]


def calculate():
    cases = {}

    def visit(side, key, terms, area):
        cases.setdefault(side, {})[key] = collect(side, key, terms, area)

    report, rows = hist.compare_history(collect=visit)
    if (
        report != hist.load(hist.OUT)
        or report["threshold_ppb"] != REL
        or report["zero_prefix"] != 829
        or report["reference"] != "d6"
        or U != 2**40
    ):
        raise ValueError("unexpected contact history")
    stats = {}
    for side in ("plus", "minus"):
        stats[side] = {}
        for key in ("d5", "d4", "P8"):
            current = rows[side][key]
            if [r[0] for r in current] != list(range(830, 4157)):
                raise ValueError("incorrect verified range")
            results = []
            for j, metric in enumerate(("field", "signed")):
                prior = report["sides"][side][key]["groups"]["all"][metric]
                failed = [k[0] for k in current if k[j + 1][0] > REL]
                if prior["unknown"] or prior["within"] + len(failed) != 3327:
                    raise ValueError("inconsistent comparison")
                detail = {
                    "peak": prior["largest_upper_ppb"],
                    "step": prior["largest_upper_step"],
                    "failed": failed,
                }
                if key != "P8":
                    data = [r[j] for r in cases[side][key]]
                    if any(
                        a[0] != r[j + 1][1] for a, r in zip(data, current, strict=True)
                    ):
                        raise ValueError("inconsistent relative bound")
                    micro = [r for r in data if r[2] < SMALL]
                    detail.update(
                        small=len(micro),
                        worst=max((r[1] for r in micro), default=0),
                        passed=sum(verdict(r) for r in data),
                    )
                results.append(detail)
            stats[side][key] = results
    strict = hist.load(HERE.parent / "2026-12-17-continuation/slip.json")
    final = hist.ROOT / "fixed-869.json"
    if strict["last"] != 869 or strict["chain"] != hist.digest(final):
        raise ValueError("unverified continuum boundary")
    comparison = {}
    for side, paths in strict["sides"].items():
        comparison[side] = {
            path: next(r["field"] for r in paths[path]["endpoints"] if r["step"] == 864)
            for path in ("p8", "5")
        }
    return {
        "steps": sum(report["stage_counts"]),
        "stages": report["stage_counts"],
        "zero": 829,
        "source": hist.digest(hist.OUT),
        "limit_fm": LIMIT,
        "small_fm": SMALL,
        "relative_ppb": REL,
        "strict_end": strict["last"],
        "strict864": comparison,
        "stats": stats,
        "series": cases,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path)
    a = cli.parse_args()
    result = calculate()
    if a.out:
        with a.out.open("xb") as stream:
            stream.write(
                gzip.compress(
                    json.dumps(result, allow_nan=False, separators=(",", ":")).encode(),
                    mtime=0,
                )
            )
    elif result != json.loads(gzip.decompress((HERE / "contact.json.gz").read_bytes())):
        raise ValueError("contact data changed")
    print(result["stats"]["minus"])
