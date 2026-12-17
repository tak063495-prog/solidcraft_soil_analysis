"""Offline verification for the beta. Gates are distinct from research diagnostics."""

import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path

if __package__:
    from . import trial_corrections
else:
    import trial_corrections

ROOT = Path(__file__).resolve().parents[1] / "interim"
HERE = ROOT / "2026-12-17-beta"
FILES = {
    "nested.json": "d0b99d3188254aec4917ac8cdbe53d3ba6402243c28e70a9342063705b3b83fb",
    "fixed-871.json": "f3972923498759d738e20f69abff852ffd6b21b68b0193e3287eedb0fe9b2973",
    "slip.json": "753e15896feeeb53f0763f6ad77eb9621b42b767dcb15418795379cde5a810e4",
    "fixed.json": "7b2ce1024712d9b4a8a253b8922a6817e5964c0b2200b7b14f60b8a428bba2de",
    "pairs.json": "992e44b480641df48433103d689e862f9b3a320a2d130b69a46f312397544478",
    "displacement.json.gz": "94671944e36ac771406641fc1ca2c8febe108d3b4bb07caa754fcff91c2c416a",
    "static.json": "fc7596a84033796162fe9113fd6329fcb2c36ca63ced336775b6144c0f8ba503",
    "contact.json.gz": "80a5dbd2a7753a4bd107f1a29e1e2921c57e5cbe02228d254fb9b982cc0259dc",
    "controls.json": "f1b549d454573a89ae0bad8c4ccea174caf6c14bb87ffdc2fbb67d0d8ac134ee",
    "slope.json": "6644e34a345e2c3c52cb74e7381b8fa97cfb9124b73f9ddc2c4844611abc2198",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def evidence(name):
    home = ROOT / "2026-12-17-continuation" if name == "slope.json" else HERE
    if name == "fixed-871.json":
        home = ROOT / "2026-12-12-contact-trace" / "contact-travel"
    if name in {"displacement.json.gz", "pairs.json", "fixed.json"}:
        home = ROOT / "2026-12-17-rc"
    if name in {"nested.json", "slip.json"}:
        home = ROOT / "2026-12-17-rc2"
    raw = (home / name).read_bytes()
    if name.endswith(".json"):
        raw = raw.replace(b"\r\n", b"\n")
    require(
        hashlib.sha256(raw).hexdigest() == FILES[name],
        f"changed verification file {name}",
    )
    return json.loads(gzip.decompress(raw) if name.endswith(".gz") else raw)


def history(case):
    F, steps = case["factor"], case["steps"]
    rows, rust = case["history"], case["rust"]
    require(
        0 < len(rows) == rust["increments"]
        and 0 <= rust["relative_free_residual"] < 1e-9
        and 0 <= rust["reaction_error_kn"] < 1e-6
        and 0 <= rust["stress_error_kpa"] < 1e-8,
        "unverified path",
    )
    last = 0.0
    for p, mm, residual in rows:
        require(
            0 < p - last <= 1 / steps
            and p <= 1
            and math.isfinite(mm)
            and mm >= 0
            and 0 <= residual < 1.0e-9,
            f"unverified increment F={F}",
        )
        last = p
    require(last == rust["progress"], "different terminal load")
    return last == 1.0


def slope(controls, fixed, static):
    require(
        controls["mesh"] == fixed["mesh"] == static["mesh"]
        and fixed["diagonal"] == "original"
        and fixed["mode"] == "fixed"
        and not fixed["midpoints"]
        and fixed["points_per_element"] == 3
        and fixed["elements"] == static["elements"] == 6400
        and static["points"] == 19200
        and static["free"] == 25680
        and static["F"] == 1.35
        and static["source"] == fixed["sha256"],
        "different benchmark",
    )
    cases = controls["cases"]
    require(
        [(t["factor"], t["steps"]) for t in cases]
        == [(1.0, 16), (1.0, 32), (1.2, 16), (1.2, 32), (1.3, 16)],
        "missing strength or step",
    )
    full = [history(t) for t in cases]
    # Only the unreduced case is a required displacement control.
    require(all(full[:2]), "baseline gravity check incomplete")
    for j, level in enumerate(("100", "120")):
        available = all(full[j * 2 : j * 2 + 2])
        change = controls["step_change"].get(level)
        require(
            (available and change is not None and math.isfinite(change) and change >= 0)
            or (not available and change is None),
            "inconsistent increment sensitivity",
        )
    require(all(r[1] == 1.35 for r in fixed["history"]), "not at prescribed strength")
    limit = {
        "factor": 1.35,
        "steps": 16,
        "history": [[p, mm, err] for p, _, mm, err in fixed["history"]],
        "rust": fixed["rust"],
    }
    history(limit)
    section = static["section"]
    witness = section["exclusion"]
    require(
        witness["factor_milli"] == 1398
        and 0 < int(witness["work_upper_ticks"]) < int(witness["gravity_ticks"])
        and all(
            0 < section["support"][str(f)]["max_yield_ratio_upper"] < 1
            for f in (1350, 1375)
        ),
        "invalid static bracket",
    )
    discrete, check = static["stress_only"], static["independent"]
    require(
        static["original"]["load_fraction"] == fixed["rust"]["progress"]
        and discrete["load_fraction"] == 1
        and 0 <= discrete["residual"] < 1e-9
        and 0 <= check["relative_residual"] < 1e-9
        and check["yield_max_kpa"] < 0
        and discrete["max_yield_function_kPa"] < 0
        and discrete["over_1e_minus_8"] == 0
        and math.dist(check["reaction_kn"], [0, 4400]) < 1.0e-6,
        "static check failed",
    )
    return {
        "paths": cases + [limit],
        "change": controls["step_change"],
        "static": static,
    }


def contact(c):
    require(
        c["steps"] == sum(c["stages"]) == 4156
        and c["zero"] == 829
        and c["relative_ppb"] == 10**6
        and c["small_fm"] == 10**9
        and c["limit_fm"] == 10**6
        and c["strict_end"] == 869,
        "unexpected contact protocol",
    )
    for side in ("plus", "minus"):
        for key in ("d4", "d5"):
            data = c["series"][side][key]
            require(
                len(data) == 3327 and all(len(r) == 2 for r in data),
                "missing increment",
            )
            for j in range(2):
                limits = c["stats"][side][key][j]
                group = [r[j] for r in data]
                require(
                    all(
                        len(v) == 3
                        and all(type(n) is int and 0 <= n < 2**53 for n in v)
                        for v in group
                    ),
                    "invalid contact bound",
                )
                small = [a for _, a, r in group if r < c["small_fm"]]
                passed = sum(
                    p <= c["relative_ppb"]
                    and (r >= c["small_fm"] or a <= c["limit_fm"])
                    for p, a, r in group
                )
                require(
                    passed == limits["passed"]
                    and len(small) == limits["small"]
                    and max(small, default=0) == limits["worst"]
                    and max(v[0] for v in group)
                    == limits["peak"]
                    == group[limits["step"] - 830][0],
                    "different contact totals",
                )
                if key == "d5":
                    require(passed == len(group), "incomplete d5 check")
    return c


def continuous(proof, slip, baseline):
    require(
        proof["step"] == slip["last"] == baseline["strict_end"] + 2 == 871
        and proof["units"] == 10**18
        and slip["chain"] == FILES["fixed-871.json"]
        and set(slip["sides"]) == set(proof["sides"]) == {"plus", "minus"},
        "wrong contact endpoint",
    )
    results = {}
    for side, path in proof["sides"].items():
        force = path["after"]
        require(
            force["status"] == "below"
            and 0 <= force["history_upper"] <= force["upper"] < 10**8
            and 0 <= path["factor_ppb"] < 10**9
            and path["fixed_correction"]
            and len(path["correction"]) == 600
            and path["change_upper"] + path["corrected_error_upper"] <= 10**9,
            "uncertified contact correction",
        )
        group = slip["sides"][side]["5"]
        require(
            group["source"]["chain"] == slip["chain"]
            and group["source"]["base"] == path["record"]
            and [v["step"] for v in group["endpoints"]] == list(range(858, 872)),
            "different contact trajectory",
        )
        final = group["endpoints"][-1]
        require(
            all(
                final[m]["status"] == "below"
                and 0 <= final[m]["lower_ppb"] <= final[m]["upper_ppb"] <= 10**6
                for m in ("field", "signed")
            ),
            "unresolved d5 comparison",
        )
        results[side] = {
            "residual": force["upper"],
            "field": final["field"]["upper_ppb"],
            "signed": final["signed"]["upper_ppb"],
        }
    require(
        any(
            f["step"] == 864
            and f["path"] == "p8"
            and f["side"] == "minus"
            and f["metric"] == "field"
            and f["lower_ppb"] > 10**6
            for f in slip["failures"]
        ),
        "missing P8 exception",
    )
    return {"step": proof["step"], "results": results}


def check_stages(path):
    r = path["rust"]
    h = path["history"]
    require(
        path["mode"] == "reduction"
        and path["diagonal"] == "original"
        and path["elements"] == 6400
        and path["points_per_element"] == 3
        and not path["midpoints"]
        and r["progress"] == 1
        and len(h) == r["increments"]
        and 0 <= r["relative_free_residual"] < 1e-9
        and 0 <= r["stress_error_kpa"] < 1e-8
        and 0 <= r["reaction_error_kn"] < 1e-6,
        "unverified reduction path",
    )
    last_p, last_f = 0.0, 1.0
    for p, f, mm, err in h:
        require(
            (
                (0 < p - last_p <= 1 / 32 and p <= 1 and f == last_f)
                or (p == last_p == 1 and f > last_f)
            )
            and math.isfinite(mm)
            and mm >= 0
            and 0 <= err < 1e-9,
            "invalid reduction sequence",
        )
        last_p, last_f = p, f
    require(last_p == 1 and last_f > 1, "missing reduction phase")
    return h


def additional(d, slope):
    cases = d["cases"]
    require(
        d["mesh"] == slope["static"]["mesh"]
        and [(v["name"], v["factor"], v["steps"]) for v in cases]
        == [
            ("plane125s16", 1.25, 16),
            ("plane130s32", 1.3, 32),
            ("plane130s64", 1.3, 64),
            ("direct130", 1.3, 16),
            ("return130", 1.3, 16),
            ("guard130", 1.3, 16),
        ],
        "different controls",
    )
    for test in cases:
        history(test)
    base = slope["paths"]
    slope["paths"] = base[:4] + cases[:1] + [base[4]] + cases[1:3] + base[5:]
    targets = {"reductions40": 1.30, "reductions80": 1.30, "restart135": 1.35}
    require(set(d["staged"]) == set(targets), "missing reduction trial")
    for name, path in d["staged"].items():
        check_stages(path)
        require(
            path["history"][-1][1] <= targets[name], "overshot prescribed reduction"
        )
    return {"other": cases[3:], "staged": d["staged"], "targets": targets}


def reduction(d, mesh):
    require(
        d["mesh"] == mesh and [p["target"] for p in d["pairs"]] == [1.3, 1.33, 1.3375],
        "wrong reduction targets",
    )
    names = []
    for pair in d["pairs"]:
        branches = pair["paths"]
        coarse, fine = pair["step_counts"]
        n = pair["common"]
        require(
            n > 0
            and 0 < coarse < fine
            and 0 <= pair["peak_point"] < 661
            and all(
                math.isfinite(x) and x >= 0
                for x in (pair["relative"], pair["max_change_mm"])
            ),
            "invalid refinement",
        )
        ref = None
        for name, steps in zip(branches, (coarse, fine), strict=True):
            names.append(name)
            path = d["paths"][name]
            h = check_stages(path)
            require(len(h) == n + steps, "different increment count")
            require(
                h[n - 1][:2] == [1, pair["start"]]
                and h[-1][1] == pair["target"]
                and (ref is None or ref == h[:n]),
                "different reduction prefix or endpoint",
            )
            ref = h[:n]
    require(
        len(set(names)) == len(names) == len(d["paths"]), "duplicate reduction records"
    )
    return d


def nested(d, additional, mesh):
    """Compare only equilibrated samples at shared, actually visited factors."""
    n = d["gravity"]
    paths = d["paths"]
    base = additional["staged"]["reductions40"]
    first = paths["reductions40"]
    require(
        d["mesh"] == mesh and n == 33 and all(first[k] == v for k, v in base.items()),
        "different nested baseline",
    )
    knots = [r[1] for r in base["history"][n - 1 :]]
    selected = []
    for name, case in paths.items():
        h = check_stages(case)
        factors = [r[1] for r in h[n - 1 :]]
        count = case["divisions"]
        require(
            type(count) is int
            and count in (1, 2, 4, 8)
            and h[:n] == base["history"][:n]
            and 1 < factors[-1] <= knots[-1]
            and len(h) - n == case["steps"],
            "wrong gravity or reduction count",
        )
        maximum = max(b - a for a, b in itertools.pairwise(factors))
        require(
            case["max_delta"] == maximum and maximum <= 0.025 / count + 5e-16,
            "wrong reduction step",
        )
        for a, b in itertools.pairwise(knots):
            for j in range(1, count + 1):
                v = b if j == count else a + (b - a) * j / count
                require(v > factors[-1] or v in factors, "missing nested knot")
        if case["selected"]:
            selected.append(name)
    require(
        [paths[k]["divisions"] for k in selected] == [1, 2, 4, 8]
        and len(d["comparisons"]) == 3,
        "missing refinement",
    )
    for i, pair in enumerate(d["comparisons"]):
        require(pair["paths"] == selected[i : i + 2], "different levels")
        stop = min(paths[key]["history"][-1][1] for key in pair["paths"])
        require(
            [r["F"] for r in pair["rows"]] == [k for k in knots[1:] if k <= stop],
            "missing or extrapolated state",
        )
        for r in pair["rows"]:
            require(
                0 <= r["peak_point"] < 661
                and all(
                    math.isfinite(r[k]) and r[k] >= 0 for k in ("relative", "max_mm")
                ),
                "invalid point comparison",
            )
    same = d["same_count"]
    require(
        paths["fourD"]["steps"] == paths["fourE"]["steps"]
        and all(
            paths[name]["history"][-1][1] == 1.3 and paths[name]["divisions"] == 4
            for name in ("fourD", "fourE")
        )
        and all(math.isfinite(same[k]) and same[k] >= 0 for k in ("relative", "max_mm"))
        and 0 <= same["peak_point"] < 661,
        "invalid same-count comparison",
    )
    require(set(d["fixed"]) == {"g130", "g135"}, "missing fixed run")
    for case in d["fixed"].values():
        history(case)
    return d


def displacement(d):
    """Cross-check the full saved displacement history, independent of slip."""
    columns = [
        "max_node_fm",
        "normal_rms_fm",
        "tangent_rms_fm",
        "jump_rms_fm",
        "jump_ppb",
    ]
    require(
        d["start"] == 830
        and d["end"] == 4156
        and d["columns"] == columns
        and set(d["sides"]) == set(d["surface"]) == {"plus", "minus"},
        "different displacement protocol",
    )
    for side, group in d["sides"].items():
        require(set(group) == {"4", "5", "6"}, "missing quadrature")
        for case in group.values():
            rows, peaks = case["rows"], case["peaks"]
            require(
                len(rows) == 3327
                and all(
                    len(row) == 5
                    and all(type(x) is int and 0 <= x < 2**53 for x in row)
                    for row in rows
                ),
                "invalid displacement history",
            )
            # Each component and the vector norm were rounded up separately.
            for _, z, t, v, _ in rows:
                require(
                    max(z, t) <= v
                    and (v == 0 or (v - 1) ** 2 < z * z + t * t)
                    and v * v >= max(0, z - 1) ** 2 + max(0, t - 1) ** 2,
                    "inconsistent displacement norms",
                )
            for j, k in enumerate(columns):
                peak = max(range(len(rows)), key=lambda i: rows[i][j])
                require(
                    peaks[k] == [rows[peak][j], 830 + peak],
                    "incorrect displacement peak",
                )
        for metric in columns:
            coarse, mid, fine = [group[k]["peaks"][metric][0] for k in ("4", "5", "6")]
            require(
                fine < mid < coarse,
                f"displacement peak did not decrease {side} {metric}",
            )
    return d


def render():
    pack = {
        "displacement": displacement(evidence("displacement.json.gz")),
        "contact": contact(evidence("contact.json.gz")),
        "slope": slope(
            evidence("controls.json"), evidence("slope.json"), evidence("static.json")
        ),
    }
    require(
        trial_corrections.audit(FILES["fixed-871.json"]) == 16800,
        "wrong correction count",
    )
    pack["continuous"] = continuous(
        evidence("fixed-871.json"), evidence("slip.json"), pack["contact"]
    )
    pack["reduction"] = reduction(
        evidence("pairs.json"), pack["slope"]["static"]["mesh"]
    )
    pack["additional"] = additional(evidence("fixed.json"), pack["slope"])
    pack["nested"] = nested(
        evidence("nested.json"), pack["additional"], pack["slope"]["static"]["mesh"]
    )
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf8")
    require(template.count("__EVIDENCE__") == 1, "invalid verification template")
    data = json.dumps(pack, separators=(",", ":"), allow_nan=False)
    return template.replace("__EVIDENCE__", data.replace("<", "\\u003c")).encode("utf8")
