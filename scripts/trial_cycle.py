"""Verification gates for the discrete cycle and original-connectivity load tests."""

import itertools
import math
import re
from bisect import bisect_left

ENDS = (512, 1024, 1536, 2048, 3072, 3644, 4156)
SAMPLES = 18432


def require(ok):
    if not ok:
        raise ValueError("inconsistent verification data")


def cycles(data, *, fine=False):
    require(
        set(data)
        == ({"5plus", "5minus"} if fine else {"4plus", "4minus", "5plus", "5minus"})
    )
    samples = 4 * SAMPLES if fine else SAMPLES
    for key, record in data.items():
        for name in ("reference", "sha256"):
            require(re.fullmatch("[0-9a-f]{64}", record[name]))
        full = fine or key.startswith("4")
        first, n = (1, 4156) if full else (829, 196)
        rows, gap = record["rows"], record["gap_m"]
        require(
            len(gap) == len(rows) == n and all(math.isfinite(v) and v >= 0 for v in gap)
        )
        for j, row in enumerate(rows, first):
            require(all(math.isfinite(v) for v in row) and j == row[0])
            if full:
                _, stage, it, error, *values = row
                counts = values[:3]
                require(
                    stage == bisect_left(ENDS, j) and 1 <= it <= 20 and int(it) == it
                )
                require(all(int(v) == v and v >= 0 for v in values[:4]))
                require(sum(counts) == samples and values[3] >= samples)
            else:
                _, it, points, visits, error = row
                require(
                    1 <= it <= 16
                    and int(it) == it
                    and 0 <= points <= 4 * SAMPLES
                    and points <= visits <= 4 * SAMPLES * it
                )
                require(points % 36 == visits % 36 == 0)
            require(0 <= error < 1e-10)
        if full:
            require(
                any(
                    row[4] == samples and nxt[4] < samples
                    for row, nxt in itertools.pairwise(rows)
                )
            )
    return data


def fine_cycles(items, original, mixed_data):
    cycles(items, fine=True)
    for key, item in items.items():
        coarse = mixed_data["4" + key[1:]]
        require(
            item["coarse"] == coarse["sha256"]
            and item["reference"] == original[key]["reference"]
        )
        require(
            len(item["delta"]) == 4156
            and all(math.isfinite(v) and v >= 0 for v in item["delta"])
        )
        require(
            all(r[1] == t[1] for r, t in zip(item["rows"], coarse["rows"], strict=True))
        )
    return items


def opening(items, fine):
    require(set(items) == {"plus", "minus"})
    for side, doc in items.items():
        before = fine["5" + side]
        require(doc["side"] == side and doc["base"] == before["sha256"])
        require(0 <= doc["residual"] < 1e-10 and len(doc["rows"]) == 223)
        require(
            all(re.fullmatch("[0-9a-f]{64}", doc[k]) for k in ("reference", "sha256"))
        )
        for values in (doc["delta"], doc["gap_m"]):
            require(
                len(values) == 223 and all(math.isfinite(z) and z >= 0 for z in values)
            )
        for step, row in enumerate(doc["rows"], 829):
            require(len(row) == 10 and all(math.isfinite(v) for v in row))
            require(
                step == row[0]
                and row[1] == before["rows"][step - 1][1]
                and 1 <= row[2] <= 20
            )
            require(
                0 <= row[3] < 1e-10 and sum(row[4:7]) == 294912 and row[7] >= 294912
            )
        require(doc["rows"][0][5] == 294912 and doc["rows"][-1][4] == 294912)
    return items


def mixed(items, base):
    require(set(items) == {"4plus", "4minus"})
    cycles({**base, **items})
    for key, item in items.items():
        raw = base[key]
        require(
            raw["reference"] == item["reference"] and raw["sha256"] != item["sha256"]
        )
        require(max(item["gap_m"]) < max(raw["gap_m"]))
    return items


def normal(item, side, base):
    require(
        item["restart"] == base["sha256"]
        and item["side"] == side
        and item["depth"] == 7
    )
    rows = item["rows"]
    require(len(rows) == 70 and base["rows"][2002][4] == SAMPLES)
    for j, (step, it, ratio, delta, change) in enumerate(rows, 3544):
        before = base["gap_m"][j - 1]
        require(step == j and 1 <= it <= 20 and int(it) == it and 0 <= ratio < 1e-10)
        require(all(math.isfinite(x) and x >= 0 for x in (delta, change)))
        require(
            abs(change - delta) <= before + 1e-17 and before <= change + delta + 1e-17
        )
    require(
        max(base["gap_m"]) == base["gap_m"][3603] and rows[60][3] < base["gap_m"][3603]
    )
    return rows


def bisection(data, base, history, *, extended=False):
    paths = data["paths"]
    require(
        data["mesh"] == base["mesh"]
        and set(paths)
        == (
            {"baseA", "halfRedo", "extra", "seek", "deep"}
            if extended
            else {"baseA", "halfRedo", "extra", "seek"}
        )
    )
    for key in ("baseA", "halfRedo"):
        require(paths[key] == base["paths"][key])
    require(set(data["shared"]) == set(paths) - {"baseA"})
    for key, n in (("extra", 99), ("seek", 122)):
        require(paths[key]["history"][:n] == paths["halfRedo"]["history"][:n])
    require(paths["halfRedo"]["rust"]["progress"] < paths["seek"]["rust"]["progress"])
    if extended:
        deep = paths["deep"]
        require(deep["history"][:123] == paths["halfRedo"]["history"][:123])
        require(deep["rust"]["progress"] > paths["seek"]["rust"]["progress"])
    for key, rec in data["shared"].items():
        case = paths[key]
        require(not history(case) and case["steps"] == 32 and case["factor"] == 1.35)
        levels = {v[0] for v in case["history"]}
        prev = 0
        common = []
        for p, *_ in paths["baseA"]["history"]:
            require(all(t in levels or t > max(levels) for t in ((prev + p) / 2, p)))
            if p in levels:
                common.append(p)
            prev = p
        require(
            rec["parent"] == "baseA"
            and common
            and [v["load"] for v in rec["rows"]] == common
        )
        previous = [v["load"] for v in data["shared"]["seek"]["rows"]]
        if key == "deep":
            require(common[: len(previous)] == previous and len(common) > len(previous))
        else:
            require(common == previous)
        for v in rec["rows"]:
            require(
                0 <= v["peak_point"] < 661
                and all(
                    math.isfinite(v[k]) and v[k] >= 0 for k in ("relative", "max_mm")
                )
            )
    return data


def trial(item, incoming, prior):
    require(item["step"] == 877 and item["prior"] == prior)
    require(set(item["sides"]) == set(incoming) == {"plus", "minus"})
    result = {}
    for side, row in item["sides"].items():
        a = row["after"]
        require(
            re.fullmatch("[0-9a-f]{64}", row["sha256"])
            and 0 <= row["factor_ppb"] < 10**9
        )
        require(
            a["status"] == "unresolved"
            and a["history_upper"] == incoming[side]
            and 0
            <= a["lower"]
            < 10**8
            <= a["upper"]
            == min(a["mixed_upper"], a["sum_upper"])
            and a["depth"] == 15
            and a["visits"] > 0
        )
        result[side] = a["upper"]
    return result


def shifted(item, side, trial, prior):
    after = item["after"]
    require(item["side"] == side and item["prior"] == prior and item["step"] == 877)
    require(
        trial[side] == item["original"] and re.fullmatch("[0-9a-f]{64}", item["sha256"])
    )
    require(len(item["field"]) == 600 and all(math.isfinite(x) for x in item["field"]))
    require(
        0 < item["shift_upper"] <= item["distance_upper"]
        and item["distance_upper"] + item["change_upper"] < 10**9
    )
    require(
        after["status"] == "below"
        and 0
        <= after["lower"]
        <= after["upper"]
        == min(after["sum_upper"], after["mixed_upper"])
        and after["sum_upper"] < 10**8
        and after["history_upper"] <= after["upper"]
    )
    return {
        "force": after["upper"],
        "triangle": after["sum_upper"],
        "shift": item["shift_upper"],
    }
