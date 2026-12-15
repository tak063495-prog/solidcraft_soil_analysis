"""Localize both remaining coarse increases at the lower recontact floor."""

import argparse
import math
from pathlib import Path

import numpy as np
from closed_loading import BASE_SHA, HERE, LEVELS, ORIGINAL, read, require, save, sha
from recontact_bridge import SOURCE
from recontact_bridge_audit import OUT as BRIDGE
from recontact_bridge_audit import validate
from recontact_carry import load_values
from work_attribution import COUNT, GRID, PAIRS, STAGES, ZONES, dyadic, entries

OUT = HERE / "bridge-residual.json"
PIN = "58d0353d2772dc42562fdffac3d1550026cce539194d2421605258acecca1e68"


def reactions(folder, trial):
    arrays = []
    for n in LEVELS:
        path = folder / str(n) / "fields" / "reaction.bin"
        meta = trial["levels"][str(n)]["fields"]["fields"]["reaction"]
        require(
            meta["shape"] == [54, 3]
            and meta["dtype"] == "<f8"
            and sha(path) == meta["sha256"],
            "wrong reactions",
        )
        data = np.fromfile(path, dtype="<f8").reshape(COUNT, 54, 3)
        arrays.append(data[3 * GRID : 4 * GRID])
    return np.stack(arrays)


def reaction_parts(values, trials):
    require(values.shape == (2, 3, GRID, 54, 3), "expected full recontact fields")
    rows, unit = dyadic(values)
    parts = {}
    for i, pair in enumerate(PAIRS):
        diffs = rows[:, i] - rows[:, i + 1]
        squares = (diffs * diffs).sum(axis=(2, 3))
        for trial, v in zip(trials, squares, strict=True):
            norm = trial["fields"]["reaction"]["by_stage"]["recontact"][pair + "_norm"]
            require(
                math.isclose(math.sqrt(sum(v) / unit**2), norm, rel_tol=1e-12),
                "wrong reaction gap",
            )
        delta = squares[1] - squares[0]
        a, b = diffs
        shift = rows[1] - rows[0]
        weight = a + b
        local = np.stack([shift[i] * weight, -shift[i + 1] * weight])
        require(
            np.array_equal(local.sum(axis=(0, 2, 3)), delta),
            "different nodal contributions",
        )
        windows = {}
        for key in ("all_open", "partial", "closed_start", "closed_tail"):
            left, right = ZONES[key]
            subset = local[:, left - 3 * GRID : right - 3 * GRID]
            windows[key] = list(map(int, subset.sum(axis=(1, 2, 3))))
        total = int(sum(delta))
        require(
            sum(map(sum, windows.values())) == total, "different recontact intervals"
        )
        nodes = local.sum(axis=(0, 1, 3))
        require(sum(nodes) == total, "different reaction nodes")
        parts[pair] = {
            "denominator_power": (unit**2).bit_length() - 1,
            "total": total,
            "parts": windows,
            "samples": list(map(int, delta)),
            "nodes": list(map(int, nodes)),
        }
    return parts


def study(base, root):
    require(sha(BRIDGE) == PIN, "wrong bridge reference")
    data = read(BRIDGE)
    validate(data)
    lower = data["cases"]["lower"]
    trials = (read(ORIGINAL), lower["trial"])
    folders = (base, root / "lower")
    old = read(SOURCE)
    first = min(old["shear"]["first_slip"])
    last = max(old["shear"]["first_slip"])
    change = old["limits"]["256"]["first_changed_interval"]
    require(1 < first < last < change <= GRID, "unordered sliding transitions")
    zones = {
        "geostatic": ZONES["geostatic"],
        "sticking": (GRID, GRID + first - 1),
        "transition": (GRID + first - 1, GRID + last),
        "sliding": (GRID + last, GRID + change - 1),
        "changed_tail": (GRID + change - 1, 2 * GRID),
        **{k: v for k, v in ZONES.items() if v[0] >= 2 * GRID},
    }
    values = np.stack(
        [
            load_values(folder, trial)
            for folder, trial in zip(folders, trials, strict=True)
        ]
    )
    work, unit = dyadic(values)
    stages = {s: (j * GRID, (j + 1) * GRID) for j, s in enumerate(STAGES)}
    result = {"sources": [BASE_SHA, PIN], "limits": [first, last, change], "shear": {}}
    for i, pair in enumerate(PAIRS):
        cells, seen = entries(work[:, i : i + 2], zones, stages)
        ref = lower["work"]["baseline"][pair]
        expected = ref["sources"]["shear"]
        partial = {
            k: cells[k] for k in ("sticking", "transition", "sliding", "changed_tail")
        }
        require(
            ref["common"]["denominator_power"] == (unit**2).bit_length() - 1
            and seen == ref["observed"],
            "wrong observed gaps",
        )
        for stage, terms in expected.items():
            require(
                [sum(v[stage][j] for v in partial.values()) for j in (0, 1)] == terms,
                "wrong shear balance",
            )
        result["shear"][pair] = {
            "denominator_power": ref["common"]["denominator_power"],
            "parts": partial,
        }
    fields = np.stack(
        [
            reactions(folder, trial)
            for folder, trial in zip(folders, trials, strict=True)
        ]
    )
    result["reaction"] = reaction_parts(fields, trials)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("root", type=Path)
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    result = study(a.base, a.root)
    if a.check:
        require(read(OUT) == result, "changed lower-floor decomposition")
    else:
        save(OUT, result)
    for pair in PAIRS:
        s = result["shear"][pair]
        r = result["reaction"][pair]
        print(
            pair,
            "work",
            [
                sum(map(sum, v.values())) * 1e12 / 2 ** s["denominator_power"]
                for v in s["parts"].values()
            ],
        )
        print(
            pair,
            "reaction",
            r["total"] / 2 ** r["denominator_power"],
            [sum(v) / r["total"] for v in r["parts"].values()],
        )
