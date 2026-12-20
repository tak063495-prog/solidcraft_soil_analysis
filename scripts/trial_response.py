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
