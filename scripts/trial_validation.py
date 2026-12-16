"""Offline verification for the beta. Gates are distinct from research diagnostics."""

import gzip
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "interim"
HERE = ROOT / "2026-12-17-beta"
FILES = {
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


def render():
    pack = {
        "contact": contact(evidence("contact.json.gz")),
        "slope": slope(
            evidence("controls.json"), evidence("slope.json"), evidence("static.json")
        ),
    }
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf8")
    require(template.count("__EVIDENCE__") == 1, "invalid verification template")
    data = json.dumps(pack, separators=(",", ":"), allow_nan=False)
    return template.replace("__EVIDENCE__", data.replace("<", "\\u003c")).encode("utf8")
