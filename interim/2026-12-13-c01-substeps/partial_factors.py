"""Compare all four C-01 combinations and split the two changes to the level gaps."""

import argparse
import math
from pathlib import Path

import numpy as np
from boundary_reaction import dyadic
from matched_audit import (
    GRID,
    HERE,
    LEVELS,
    PARTIAL_SHA,
    STAGES,
    audit,
    fields,
    prefix,
    read,
    require,
    save,
    sha,
)

BOTH_SHA = "73d68985e78638c267ae339778cdb1824183e182395f8e7fc581311f0d5ae483"
CASES = ("baseline", "partial_open", "partial_recontact", "partial_double")
METRICS = ("reaction", "plastic_dissipation")
PAIRS = ("coarse", "fine")
WINDOWS = (*STAGES, "common")
START = STAGES.index("recontact")
NAMES = (
    "baseline",
    "open",
    "recontact",
    "both",
    "open_term",
    "recontact_term",
    "mixed_term",
    "mixed_squared",
    "overlap",
    "mixed_effect",
)


def terms(gaps):
    """Four squared gaps and two exact identities, evaluated on the original grid."""
    require(
        gaps.dtype == object and gaps.ndim >= 2 and len(gaps) == 4 and gaps.size > 0,
        "invalid factor levels",
    )
    a, b, c, d = gaps
    x, y = b - a, c - a
    z = d - b - c + a
    weight = d + a

    def dot(p, q):
        return (p * q).sum()

    raw = [dot(r, r) for r in gaps]
    contributions = [dot(r, weight) for r in (x, y, z)]
    require(sum(contributions) == raw[3] - raw[0], "unbalanced total")
    overlap = 2 * dot(x, y)
    mixed = dot(z, d + b + c - a)
    require(
        overlap + mixed == raw[3] - raw[1] - raw[2] + raw[0], "unbalanced interaction"
    )
    return [*raw, *contributions, dot(z, z), overlap, mixed]


def combine(items):
    """Sum the integer terms across intervals before converting to display units."""
    denominator = max(d for d, _ in items)
    require(
        all(d > 0 and d & (d - 1) == 0 and len(row) == len(NAMES) for d, row in items),
        "wrong scales",
    )
    return denominator, [
        sum(r[i] * (denominator // d) for d, r in items) for i in range(len(NAMES))
    ]


def decompose(samples):
    require(
        samples.ndim >= 4 and samples.shape[:2] == (4, 3) and samples.shape[2] > 0,
        "invalid sample grid",
    )
    cells = [[], []]
    for first in range(0, samples.shape[2], 16):
        block, unit = dyadic(samples[:, :, first : first + 16])
        for j in range(2):
            cells[j].append((unit * unit, terms(block[:, j] - block[:, j + 1])))
    return [combine(row) for row in cells]


def displayed(entry, expected):
    scale, values = entry
    data = dict(zip(NAMES, (v / scale for v in values), strict=True))
    for value, norm in zip(values[:4], expected, strict=True):
        require(
            math.isclose(math.sqrt(value / scale), norm, rel_tol=1e-12),
            "different original norm",
        )
    return {
        "values": data,
        "denominator_power": scale.bit_length() - 1,
        "numerators": list(map(str, values)),
    }


def breakdown(reports, streams, name):
    arrays = [[h.grid(name, GRID) for h in group] for group in streams]
    chunks = []
    for i in range(len(STAGES)):
        span = slice(i * GRID, (i + 1) * GRID)
        values = np.stack([[v[span] for v in group] for group in arrays])
        chunks.append(decompose(values))
    chunks.append([combine(pair) for pair in zip(*chunks, strict=True)])
    scores = [r["fields"][name] for r in reports]
    out = {}
    for i, (stage, rows) in enumerate(zip(WINDOWS, chunks, strict=True)):
        target = [
            r["common"] if stage == "common" else r["by_stage"][stage] for r in scores
        ]
        out[stage] = {}
        for pair, entry in zip(PAIRS, rows, strict=True):
            if i < START:
                require(entry[1][7] == 0, "unexpected interaction before recontact")
            norms = [r[pair + "_norm"] for r in target]
            out[stage][pair] = displayed(entry, norms)
    return out


def study(baseline, opening, recontact, both):
    old = HERE / "partial-double.json"
    require(
        sha(HERE / "partial-12.json") == PARTIAL_SHA and sha(old) == BOTH_SHA,
        "changed references",
    )
    records = {}
    bank = {}
    for label, folder, mode in (
        ("partial_open", opening, {"partial_only": "open"}),
        ("partial_recontact", recontact, {"partial_only": "recontact"}),
        ("partial_double", both, {"partial_double": True}),
    ):
        histories = {}
        record = audit(baseline, folder, histories=histories, **mode)
        if label == "partial_double":
            require(record == read(old), "different combined comparison")
        records[label] = record
        bank[label] = [histories[n][1] for n in LEVELS]
        if label == "partial_open":
            bank["baseline"] = [histories[n][0] for n in LEVELS]
    result = {
        "reference": PARTIAL_SHA,
        "combined": BOTH_SHA,
        "single": {name: records[name] for name in CASES[1:3]},
        "order": list(CASES),
        "terms": list(NAMES),
    }
    reports = [
        read(HERE / "partial-12.json"),
        *(records[name][name] for name in CASES[1:]),
    ]
    if not all("verdict" in report for report in reports):
        return result
    shared = {}
    for i, n in enumerate(LEVELS):
        k = str(n)
        a, b = (report["levels"][k] for report in (reports[1], reports[3]))
        shared[k] = {
            **prefix(a, b, (opening / k, both / k), split=START),
            **fields(bank["partial_open"][i], bank["partial_double"][i], split=START),
        }
    result["shared_opening"] = shared
    result["effects"] = {
        name: breakdown(reports, [bank[k] for k in CASES], name) for name in METRICS
    }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("baseline", "opening", "recontact", "both", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--check", action="store_true")
    a = parser.parse_args()
    data = study(a.baseline, a.opening, a.recontact, a.both)
    if a.check:
        require(read(a.output) == data, "different partial factor comparison")
    else:
        save(a.output, data)
    for name, row in data["single"].items():
        print(name, row[name]["passed"], row[name].get("verdict"))
