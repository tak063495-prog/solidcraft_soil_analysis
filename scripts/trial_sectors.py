"""Validate the spatial decomposition of the two 864 histories without FE libraries."""

from math import isqrt

N = 2048


def require(ok):
    if not ok:
        raise ValueError("inconsistent slip decomposition")


def bounds(a, b, u, v):
    require(0 <= a <= b and 0 < u <= v)
    return isqrt(a * 10**18 // v), isqrt(b * 10**18 // u) + 1


def local_map(data, archived):
    require(set(data) == {"p8", "5"})
    result = {}
    reference = None
    for key, z in data.items():
        baseline = archived["sides"]["minus"][key]
        ref = next(it for it in baseline["endpoints"] if it["step"] == 864)
        require(
            z["step"] == 864
            and z["path"] == key
            and z["side"] == "minus"
            and z["depth"] == 9
            and z["active_parents"] == 830
            and z["width"] == 110
            and z["source"]["stored"] == baseline["source"]["stored"]
            and z["source"]["base"] == baseline["source"]["base"]
            and z["source"]["chain"] == data["p8"]["source"]["chain"]
        )
        cells = z["cells"]
        require(
            len(cells) == N
            and all(type(a) is int and type(b) is int and 0 <= a <= b for a, b in cells)
        )
        low, high, u, v = z["squares"]
        require(sum(a for a, _ in cells) == low and sum(b for _, b in cells) == high)
        require(reference is None or reference == (u, v))
        reference = (u, v)
        for metric, field in (("field", "squares"), ("signed", "signed_squares")):
            a, b = bounds(*z[field])
            require(a <= ref[metric]["upper_ppb"] and b >= ref[metric]["lower_ppb"])
            if key == "p8":
                require(ref[field] == z[field] and ref["depth"] == 9)
        interval = bounds(low, high, u, v)
        require(interval == (z["field"]["lower_ppb"], z["field"]["upper_ppb"]))
        require(
            (key == "p8" and low * 10**6 > v and z["field"]["status"] == "exceeds")
            or (key == "5" and high * 10**6 <= u and z["field"]["status"] == "below")
        )
        result[key] = {
            "range": interval,
            "cells": [bounds(a, b, u, v) for a, b in cells],
        }
    cells = data["p8"]["cells"]
    # The second input face has x >= y. A low bound on this face and
    # a high bound on the complement give a lower bound on its share.
    a = sum(lo for lo, _ in cells[N // 2 :])
    b = sum(hi for _, hi in cells[: N // 2])
    require(a * 10**6 > v)
    result["share_ppm"] = a * 10**6 // (a + b)
    ranked = sorted(range(N), key=lambda i: -cells[i][0])
    partial = 0
    selected = []
    for i in ranked:
        partial += cells[i][0]
        selected.append(i)
        if partial * 10**6 > v:
            break
    result.update(selected=selected, lower_ppb=isqrt(partial * 10**18 // v))
    return result


METRICS = (
    "area",
    "outside",
    "change",
    "radial",
    "transverse",
    "sliding",
    "sliding_area",
    "driver",
    "tangent_input",
    "normal_input",
)


def progression(data, archive, selected, chain):
    """Check square sums as integers and pass only small rounded bounds to JS."""
    require(set(data) == {"p8", "5"} and len(selected) == 251)
    reference = {}
    results = {}
    for path, series in data.items():
        src = series["source"]
        baseline = archive["sides"]["minus"][path]
        require(
            series["path"] == path
            and series["side"] == "minus"
            and (series["depth"], series["width"], series["active"]) == (9, 116, 942)
            and series["selected"] == len(selected)
            and src["chain"] == chain
            and all(src[k] == baseline["source"][k] for k in ("base", "stored"))
            and (series["first"], series["last"]) == (852, 868)
            and [r["step"] for r in series["rows"]] == list(range(852, 869))
        )
        prior = {r["step"]: r["field"] for r in baseline["endpoints"]}
        result = []
        for row in series["rows"]:
            j = row["step"]
            (count,) = row["sliding_cells"]
            low, high, u, v = row["squares"]
            require(
                all(type(x) is int for x in (count, low, high, u, v))
                and 0 < count <= series["active"] * 4**4
                and reference.setdefault(j, (u, v)) == (u, v)
                and all(
                    len(row[k]) == 2 and all(type(x) is int for x in row[k])
                    for k in METRICS
                )
            )
            for i in (0, 1):
                require(
                    row["area"][i] + row["outside"][i]
                    == row["squares"][i]
                    == row["radial"][i] + row["transverse"][i]
                    and row["sliding_area"][i] <= row["sliding"][i] <= row["radial"][i]
                    and row["sliding_area"][i] <= row["area"][i]
                )
            a, b = bounds(low, high, u, v)
            if j in prior:
                require(a <= prior[j]["upper_ppb"] and b >= prior[j]["lower_ppb"])
            ranges = {k: bounds(*row[k], u, v) for k in METRICS}
            require(all(hi < 2**53 for _, hi in ranges.values()) and b < 2**53)
            result.append({"step": j, "count": count, "total": (a, b), **ranges})
        results[path] = result
    point = results["p8"][12]
    require(
        point["sliding_area"][0] > 10**6
        and point["tangent_input"][0] - point["normal_input"][1] > 10**6
        and all(row["total"][1] <= 10**6 for row in results["5"])
        and [row["step"] for row in results["p8"] if row["total"][0] > 10**6]
        == [852, 864]
    )
    return results
