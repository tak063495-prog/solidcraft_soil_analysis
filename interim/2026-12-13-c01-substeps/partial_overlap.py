"""Compare four shared boundary levels without treating them as a resolution test."""

import argparse
import math
from pathlib import Path

import numpy as np
from assess import CATEGORIES, GRID, STAGES, History
from native_opening import HERE, LEVELS, PARTIAL, read, receipt, require, save, sha
from opening_pair import prefix

START = STAGES.index("open") * GRID


def samples():
    """Map the first 12 of 256 original samples to the whole partial opening."""
    require(GRID == 256, "grid changed")
    for i in range(1, 5):
        a, b = 3 * i, 64 * i
        x = 0.04 + (0.75 - 0.04) * (a / GRID)
        y = 0.04 + (PARTIAL - 0.04) * (b / GRID)
        require(abs(x - y) <= math.ulp(x), "boundary mismatch")
        yield a, b, x, y


def load_history(folder, entry, n, partial):
    record = receipt(folder, n, partial=partial)
    require(
        entry["receipt"] == record == read(folder / "receipt.json"),
        "wrong solver inputs",
    )
    h = History(
        folder / "fields", "native", GRID, read(folder / "result.json")["stages"]
    )
    require(
        h.meta == entry["fields"] and h.count >= START + GRID,
        "missing opening endpoint",
    )
    return h


def compare(a, b):
    keys = a.meta["fields"].keys()
    require(len(keys) == 22 and keys == b.meta["fields"].keys(), "different fields")
    rows = [
        {
            "sample_75": i,
            "sample_partial": j,
            "factor_75": x,
            "factor_partial": y,
            "mismatches": {},
            "norms": {},
        }
        for i, j, x, y in samples()
    ]
    for key in keys:
        left = a.grid(key, GRID)
        right = b.grid(key, GRID)
        require(
            np.array_equal(left[:START], right[:START]), "changed pre-opening field"
        )
        for row in rows:
            x = left[START + row["sample_75"] - 1]
            y = right[START + row["sample_partial"] - 1]
            if key in CATEGORIES:
                row["mismatches"][key] = int(np.count_nonzero(x != y))
                if key == "contact_status":
                    row["open"] = [int(np.count_nonzero(z == 0)) for z in (x, y)]
            else:
                value = math.hypot(*(y - x).flat)
                require(math.isfinite(value), "nonfinite difference")
                row["norms"][key] = value
    return rows


def analyze(original, partial, n):
    a = HERE / f"opening-75-{n}.json"
    b = HERE / f"partial-12-{n}.json"
    first, second = read(a), read(b)
    require(
        first["opening"] == 0.75 and second["opening"] == PARTIAL,
        "different boundary factors",
    )
    tag = str(n)
    folders = (original / tag, partial / tag)
    x, y = first["levels"][tag], second["levels"][tag]
    return {
        "level": n,
        "reports": [sha(a), sha(b)],
        "prefix": prefix(x, y, folders, split=STAGES.index("open")),
        "samples": compare(
            load_history(folders[0], x, n, False), load_history(folders[1], y, n, True)
        ),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("original", "partial", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--level", type=int, choices=LEVELS, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = analyze(args.original, args.partial, args.level)
    if args.check:
        require(result == read(args.output), "changed overlap")
    else:
        save(args.output, result)
    for row in result["samples"]:
        print(
            row["sample_partial"],
            row["open"],
            row["mismatches"],
            row["norms"]["reaction"],
        )
