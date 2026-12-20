"""Check independent load roots and the subdivided contact rule before display."""

import math


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def replay(result, load, increments=123):
    require(
        result["increments"] == increments
        and result["progress"] == load
        and 0 <= result["relative_free_residual"] < 1e-9
        and 0 <= result["reaction_error_kn"] < 1e-6
        and 0 <= result["stress_error_kpa"] < 1e-8,
        "wrong history replay",
    )


def response(curve, roots, reference, after):
    paths = reference["paths"]
    require(
        curve["factor"] == 1.35
        and curve["mesh"] == reference["mesh"]
        and all(
            curve["sha256"][key] == paths[key]["sha256"] for key in ("baseA", "deep")
        )
        and curve["prefix"] == 122
        and curve["start"] == paths["deep"]["history"][121][0]
        and curve["target"] == paths["baseA"]["history"][54][0]
        and curve["start"] < roots["load"] < curve["target"],
        "wrong checkpoint",
    )
    rows = curve["rows"]
    grid = {}
    require(len(rows) == 111 and curve["unit_work"] > 0, "incomplete samples")
    for row in rows:
        t = row["tick"]
        require(
            type(t) is int
            and t > max(grid, default=0)
            and abs(row["work"] / curve["unit_work"] - t / 1024) < 1e-9
            and curve["start"] < row["load"] <= curve["target"]
            and 0 <= row["residual"] < 1e-9
            and row["delta_mm"] > 0,
            "invalid equilibrium",
        )
        grid[t] = row
    peak = curve["peak"]
    require(
        max(grid, key=lambda k: grid[k]["load"]) == peak
        and all(
            grid[t]["load"] < grid[peak]["load"]
            for t in (peak - 1, peak + 1, min(grid), max(grid))
        )
        and set(curve["rust"]) == {str(k) for k in (min(grid), peak, max(grid))},
        "unverified peak",
    )
    for t, item in curve["rust"].items():
        replay(item, grid[int(t)]["load"])
    p = roots["load"]
    matrix = roots["distance_mm"]
    n = len(roots["rows"])
    require(
        n == len(matrix) == 5 and all(len(r) == n for r in matrix), "incomplete roots"
    )
    prev = 0
    for i, row in enumerate(roots["rows"]):
        t = row["tick"] * 32
        a, b = grid[t - 32], grid[t]
        require(
            t > prev
            and a["work"] < row["work"] < b["work"]
            and (a["load"] - p) * (b["load"] - p) < 0
            and 0 <= row["residual"] < 1e-9
            and row["delta_mm"] > 0
            and matrix[i][i] == 0,
            "unmatched load",
        )
        replay(row["rust"], p)
        for j in range(i):
            v = roots["rows"][j]["delta_mm"]
            u = row["delta_mm"]
            require(
                1e-4 < matrix[i][j] == matrix[j][i]
                and abs(u - v) <= matrix[i][j] + 1e-10
                and matrix[i][j] <= u + v + 1e-10,
                "duplicate or inconsistent fields",
            )
        prev = t
    require(
        set(after) == {"25", "32", "45"}
        and set(after) <= {str(x["tick"]) for x in roots["rows"]},
        "different continuations",
    )
    for item in after.values():
        replay(item["rust"], curve["target"], 124)
        require(0 < item["max_mm"] < math.inf, "different displacement")
    return {"curve": curve, "roots": roots, "after": after}


def upper(row, name, key):
    low, high, ref_low, ref_high = row[key]
    require(
        all(type(x) is int for x in row[key])
        and 0 <= low <= high
        and 0 < ref_low <= ref_high
        and high * 10**6 <= ref_low,
        "excess slip",
    )
    bound = row[name]
    require(
        bound["status"] == "below"
        and bound["lower_ppb"] == math.isqrt(low * 10**18 // ref_high)
        and bound["upper_ppb"] == math.isqrt(high * 10**18 // ref_low) + 1 <= 10**6,
        "different enclosure",
    )
    return bound["upper_ppb"]


def probe_summary(doc, depth, side, cycle, dense, source):
    require(
        doc["side"] == side
        and doc["depth"] == depth
        and doc["points"] == 72 * 4**depth
        and doc["sha256"] == [cycle["sha256"], dense["sha256"]]
        and doc["d6"] == source
        and len(doc["rows"]) == 3327,
        "invalid passive grid",
    )
    maxima = [0.0] * 6
    for j, row in enumerate(doc["rows"], 830):
        require(
            j == row[0]
            and len(row) == 7
            and min(row[1:3]) > 0
            and all(math.isfinite(x) and x >= 0 for x in row),
            "invalid sampled field",
        )
        for k in range(4):
            ref = row[1 + k % 2]
            diff = row[3 + k]
            require(
                diff <= 0.001 * ref and (ref >= 1e-6 or diff <= 1e-9),
                "sample exceeds threshold",
            )
            maxima[k] = max(maxima[k], diff / ref)
            if ref < 1e-6:
                maxima[4 + k // 2] = max(maxima[4 + k // 2], diff)
    return {"points": doc["points"], "maxima": maxima, "rows": doc["rows"]}


def subdivided(shear, cycle, dense, side, chain, last):
    require(
        shear["chain"] == chain
        and shear["last"] == last
        and shear["side"] == cycle["side"] == side
        and shear["rule"] == "split"
        and shear["degree"] == 8
        and shear["points"] == cycle["points"] == 10640
        and cycle["shear"] == shear["sha256"]
        and cycle["reference"] == dense["sha256"]
        and 0 <= cycle["delta"] < 1e-15
        and len(shear["residual"]) == 196
        and all(0 <= v < 1e-10 for v in shear["residual"]),
        "incorrect integration rule",
    )
    steps = []
    for j, row in zip(range(830, last + 1), shear["steps"], strict=True):
        require(row["step"] == j, "missing slip step")
        steps.append(
            [j, upper(row, "field", "squares"), upper(row, "signed", "signed_squares")]
        )
    values = []
    require(len(cycle["rows"]) == 4156, "incomplete cycle")
    for j, (row, ref) in enumerate(zip(cycle["rows"], dense["rows"], strict=True), 1):
        k, phase, residual, open_, stick, slide, parts, diff = row
        require(
            k == ref[0] == j
            and phase == ref[1]
            and 0 <= residual < 1e-10
            and open_ + stick + slide == 10640
            and all(x >= 0 and x == int(x) for x in (open_, stick, slide, parts))
            and parts >= 10640
            and 0 <= diff
            and math.isfinite(diff),
            "bad contact state",
        )
        values.append([j, residual, diff])
    return {"steps": steps, "values": values}


def perturbations(doc, split, roots, curve):
    """Validate local response against both the 122-step prefix and the five centers."""
    load = roots["load"]
    require(
        doc["sha256"]["roots"] == roots["sha256"]
        and doc["sha256"]["deep"] == curve["sha256"]["deep"]
        and doc["load"] == load
        and len(doc["rows"]) == 5
        and len(doc["min_distance_mm"]) == 7
        and all(1e-4 < v < math.inf for v in doc["min_distance_mm"]),
        "wrong perturbation set",
    )
    for i, (row, root) in enumerate(zip(doc["rows"], roots["rows"], strict=True), 1):
        points = row["points"]
        slope = row["tangent"]
        require(
            row["root"] == i
            and 0 < abs(slope) < math.inf
            and len(row["secants"]) == 3
            and [u["offset"] for u in points] == [0, -9, 9, -8, 8, -7, 7]
            and abs(points[0]["work"] - root["work"]) < 1e-6
            and abs(points[0]["delta_mm"] - root["delta_mm"]) < 1e-6,
            "wrong solution",
        )
        for pt in points:
            k = pt["offset"]
            expect = load + (math.copysign(10.0 ** -abs(k), k) if k else 0)
            require(
                pt["load"] == expect
                and 0 <= pt["residual"] < 1e-9
                and 0 < pt["delta_mm"] < math.inf
                and math.isfinite(pt["work"])
                and (not k or 0 <= pt["relative_error"] < 0.04),
                "invalid perturbation",
            )
            if abs(k) == 7:
                replay(pt["rust"], expect)
        for s, lo, hi in zip(row["secants"], points[1::2], points[2::2], strict=True):
            require(
                s == (hi["work"] - lo["work"]) / (hi["load"] - lo["load"])
                and abs(s / slope - 1) < 0.04,
                "wrong slope",
            )
    mid = split["mid"]
    require(
        split["start"] == curve["start"] < load
        and mid["load"] == split["start"] + (load - split["start"]) / 2
        and 0 <= mid["residual"] < 1e-9
        and [r["seed"] for r in split["rows"]] == [3, 4]
        and 0 <= split["distance_mm"] < 1e-4,
        "wrong split",
    )
    for row in split["rows"]:
        require(
            row["load"] == load
            and 0 <= row["residual"] < 1e-9
            and abs(row["total_work"] - mid["work"] - row["work"]) < 1e-10
            and 0 < row["total_mm"] < math.inf
            and 1e-4 < row["nearest_mm"] < math.inf,
            "wrong split endpoint",
        )
        replay(row["rust"], load, 124)
    return {"roots": doc["rows"], "min": min(doc["min_distance_mm"]), "split": split}


def partitions(items, paths):
    """Keep prescribed-displacement probes separate from re-equilibrated states."""
    require(set(items) == {"baseA", "deep"}, "missing path")
    for key, count in (("baseA", 68), ("deep", 124)):
        doc = items[key]
        hist = paths[key]["history"]
        require(
            doc["key"] == key
            and doc["source"] == paths[key]["sha256"]
            and len(doc["rows"]) == len(hist) == count,
            "wrong source",
        )
        replay(doc["rust"], hist[-1][0], count)
        for i, (t, ref) in enumerate(zip(doc["rows"], hist, strict=True), 1):
            require(
                t["step"] == i
                and t["load"] == ref[0]
                and 0 <= t["mid"] < math.inf
                and len(t["samples"]) == 4
                and 0 <= t["samples"][0][0] < 1e-9
                and t["samples"][0][1] == 0,
                "changed equilibrium",
            )
            for gap, stress, point in t["samples"]:
                require(
                    0 <= gap < math.inf
                    and 0 <= stress < math.inf
                    and type(point) is int
                    and 0 <= point < 19200,
                    "invalid material probe",
                )
        for i in (1, 2, 3):
            require(
                max(t["samples"][i][0] for t in doc["rows"]) > 0,
                "empty force comparison",
            )
        expected = [] if key == "baseA" else [2, 4, 8, 16, 32, 64]
        require(
            [t["parts"] for t in doc["corrected"]] == expected, "missing corrections"
        )
        last = 0
        for t in doc["corrected"]:
            replay(t["rust"], hist[-1][0], count)
            require(
                0 <= t["gap"] < 1e-9
                and 0 < t["increment_mm"] < math.inf
                and 0 < t["original_mm"] < math.inf
                and 0 < t["previous_mm"] < math.inf
                and abs(last - t["original_mm"]) <= t["previous_mm"] + 1e-12
                and t["previous_mm"] <= last + t["original_mm"] + 1e-12
                and len(t["sha256"]) == 64,
                "invalid endpoint comparison",
            )
            last = t["original_mm"]
    return items


def directional(items, paths):
    """Validate the probes against every original load and Rust replay."""
    names = {"baseA", "deep"}
    require(set(items) == names, "missing work path")
    for key, expected in (("baseA", 68), ("deep", 124)):
        doc = items[key]
        path = paths[key]
        rows = doc["rows"]
        history = path["history"]
        require(
            doc["key"] == key
            and doc["source"] == path["sha256"]
            and len(rows) == expected + 1 == len(history) + 1
            and doc["scales"] == [0.1, 1.0, 10.0, -1.0]
            and 0 <= doc["maximum_difference"] < 1.0e-6
            and set(doc["directions"]) == names
            and doc["directions"] == items["deep"]["directions"]
            and len(doc["sample"]) == 64,
            "invalid work comparison",
        )
        replay(doc["rust"], history[-1][0], expected)
        for i, point in enumerate(rows):
            require(
                point["step"] == i
                and point["load"] == (history[i - 1][0] if i else 0.0)
                and len(point["ratios"]) == 3
                and all(
                    len(r) == 4
                    and all(math.isfinite(x) and (i or abs(x - 1) < 1.0e-12) for x in r)
                    for r in point["ratios"]
                ),
                "wrong probe",
            )
        for v in [*doc["directions"].values(), *rows]:
            require(
                abs(v["body"]) < 1.0e-17
                and len(v["xy"]) == 2
                and all(math.isfinite(x) for x in v["xy"]),
                "external work",
            )
        require(
            any(max(row["ratios"][2][:3]) < -1.0e-6 for row in rows[1:-1])
            and max(rows[-1]["ratios"][0 if key == "baseA" else 1][:3]) < -1.0e-6,
            "missing negative work",
        )
    return items


def midpoint(doc, base):
    rows = doc["history"]
    guide = base["history"]
    midpoint = (guide[54][0] + guide[55][0]) / 2
    require(
        doc["factor"] == 1.35
        and doc["steps"] == 16
        and 56 < len(rows) <= 69
        and rows[:55] == guide[:55]
        and rows[55][0] == midpoint
        and all(0 <= t[2] < 1e-9 for t in rows)
        and 0 < doc["difference_mm"] < math.inf
        and len(doc["changes"]) == len(rows) - 56,
        "invalid midpoint case",
    )
    replay(doc["rust"], rows[-1][0], len(rows))
    for j, (k, p, d) in enumerate(doc["changes"], 56):
        require(
            j == k and guide[j - 1][0] == p == rows[j][0] and 0 <= d < math.inf,
            "invalid load after midpoint",
        )
    return doc
