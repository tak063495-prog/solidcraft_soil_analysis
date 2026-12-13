"""Check the terminal local systems against scalar equations in decimal arithmetic."""

import argparse
import hashlib
import json
import math
from decimal import Decimal, localcontext
from pathlib import Path

from batch import PC, PLASTIC, STRESS, check, encode, inputs, require, save, sha
from study import payload


def scalar(x, law, state, strain):
    """Return all eight midpoint residuals, plastic strain increment and work."""
    m2 = Decimal(law["critical_state_m"]) ** 2
    kappa = Decimal(law["kappa"])
    nu = Decimal(law["poisson"])
    pc = Decimal(state[PC])
    initial = [Decimal(s) / pc for s in state[STRESS]]
    mid = [(x[i] + initial[i]) / 2 for i in range(6)]
    pm = sum(mid[:3]) / 3
    volume = (1 + Decimal(state["void_ratio"])) * (-sum(strain[:3]) / 2).exp()
    bulk = pm * volume / kappa
    shear = bulk * 3 * (1 - 2 * nu) / (2 * (1 + nu))
    isotropic = m2 * (2 * pm - (x[6] / 2).exp()) / 3
    normal = [3 * (s - pm) + isotropic for s in mid[:3]] + [6 * s for s in mid[3:]]
    flow = [x[7] * s for s in normal]
    elastic = [strain[j] - flow[j] for j in range(6)]
    ev = sum(elastic[:3])
    ds = [bulk * ev + 2 * shear * (e - ev / 3) for e in elastic[:3]] + [
        shear * e for e in elastic[3:]
    ]
    stress = [x[i] - initial[i] - ds[i] for i in range(6)]
    hardening = x[6] - volume * sum(flow[:3]) / (Decimal(law["lambda"]) - kappa)
    p = sum(x[:3]) / 3
    # Work in invariants, evaluating q^2 with pairwise normal differences.
    q2 = sum((x[i] - x[(i + 1) % 3]) ** 2 for i in range(3)) / 2 + 3 * sum(
        t * t for t in x[3:6]
    )
    ratio = x[6].exp()
    y = q2 / (m2 * ratio**2) + (p / ratio) * (p / ratio - 1)
    work = pc * sum(a * b for a, b in zip(flow, mid, strict=True))
    return stress + [hardening, y], flow, work


def quantify(case, system, end):
    with localcontext() as ctx:
        ctx.prec = 60
        x = list(map(Decimal, system["x"]))
        state = case["state"]
        args = case["law"], state, list(map(Decimal, case["strain"]))
        r, flow, work = scalar(x, *args)
        require(
            len(x) == 8
            and x[7] >= 0
            and abs(x[6]) < 100
            and sum(x[:3]) > 0
            and work >= 0,
            "invalid plastic solution",
        )
        require(len(system["jacobian_column_major"]) == 64, "incomplete Jacobian")
        h = Decimal("1e-22")
        jac_error = Decimal(0)
        for j in range(8):
            plus = x.copy()
            minus = x.copy()
            plus[j] += h
            minus[j] -= h
            rp = scalar(plus, *args)[0]
            rm = scalar(minus, *args)[0]
            for i in range(8):
                d = (rp[i] - rm[i]) / (2 * h)
                a = Decimal(system["jacobian_column_major"][j * 8 + i])
                jac_error = max(jac_error, abs(d - a) / (1 + abs(d)))
        pc = Decimal(state[PC])
        predicted = (
            [z * pc for z in x[:6]]
            + [pc * x[6].exp()]
            + [Decimal(a) + b for a, b in zip(state[PLASTIC], flow, strict=True)]
        )
        actual = end[STRESS] + [end[PC]] + end[PLASTIC]
        mismatch = max(
            abs(Decimal(a) - b) / (1 + abs(b))
            for a, b in zip(actual, predicted, strict=True)
        )
        residual = (sum(z * z for z in r)).sqrt()
        recorded = list(map(Decimal, system["residual"]))
        delta = max(abs(a - b) for a, b in zip(r, recorded, strict=True))
        return {
            "independent_norm": float(residual),
            "meets": residual < Decimal("1e-12"),
            "residual_change": float(delta),
            "jacobian_change": float(jac_error),
            "state_change": float(mismatch),
            "work": float(work),
            "multiplier": float(x[7]),
        }


def take(stream, kind):
    row = next(stream, None)
    require(row and row["event"] == kind, f"expected {kind}")
    return row


def systems(stream, case):
    expected = None
    for iteration in range(40):
        current = take(stream, "system")
        x = current["x"]
        require(
            current["iteration"] == iteration and (expected is None or x == expected),
            "unexpected Newton iterate",
        )
        norm = current["residual_norm"]
        require(
            math.isclose(math.hypot(*current["residual"]), norm, rel_tol=2e-15)
            and current["converged"] == (norm < 1e-12),
            "invalid residual",
        )
        if current["converged"]:
            require(iteration > 1, "missing initial rejection")
            return current
        direction = take(stream, "direction")
        require(direction["iteration"] == iteration, "different direction")
        dx = direction["correction"]
        for attempt in range(30):
            candidate = take(stream, "candidate")
            alpha = 2.0 ** (-attempt)
            y = [a + alpha * b for a, b in zip(x, dx, strict=True)]
            require(
                candidate["attempt"] == attempt
                and candidate["iteration"] == iteration
                and candidate["alpha"] == alpha
                and y == candidate["x"],
                "different line search",
            )
            admissible = (
                all(math.isfinite(t) for t in y)
                and abs(y[6]) < 100
                and y[7] >= 0
                and sum(y[:3]) > 0
            )
            test = candidate["residual_norm"]
            require(
                (test is not None) == admissible
                and candidate["accepted"] == (admissible and test < norm),
                "wrong acceptance",
            )
            if iteration == 0:
                require(y[7] < 0, "different initial rejection")
            if candidate["accepted"]:
                expected = y
                break
        else:
            require(iteration == 0 and dx[7] < 0, "unexpected initial guess reset")
            s = case["state"]
            expected = [y / s[PC] for y in s[STRESS]] + [0.0, 0.0]
    raise ValueError("Newton iteration limit")


def validate_one(stream, index, case, endpoint):
    first = take(stream, "begin")
    require(
        first["index"] == index
        and first["input"] == case
        and first["id"] == case["id"]
        and first["point"] == case["point"]
        and first["sha256"] == hashlib.sha256(encode(case).encode()).hexdigest(),
        "different parent",
    )
    state = case["state"].copy()
    state["void_ratio"] = math.exp(math.log(1 + state["void_ratio"])) - 1
    start = take(stream, "substep")
    plastic = take(stream, "plastic_start")
    require(
        start["index"] == 0
        and case["count"] == 1
        and state == start["state"] == plastic["state"]
        and case["strain"] == start["strain"] == plastic["strain"],
        "unexpected partition or elastic prefix",
    )
    last = systems(stream, case)
    end = take(stream, "substep_end")
    require(
        end["index"] == 0
        and end["yielded"]
        and end["state"] == endpoint["update"]["state"]
        and take(stream, "end") == dict(endpoint, index=index),
        "changed terminal update",
    )
    result = quantify(dict(case, state=state), last, end["state"])
    return {
        "id": case["id"],
        "systems": last["iteration"] + 1,
        "reported_norm": last["residual_norm"],
        **result,
    }


def inspect(folder, terminals, assessment):
    calls = inputs()
    reference = json.loads(assessment.read_bytes())
    require(sha(terminals) == reference["endpoint_sha256"], "changed comparison")
    rows = check([item for item, _ in calls], terminals.read_bytes())
    selected = [
        (item, row) for (item, error), row in zip(calls, rows, strict=True) if error
    ]
    path = folder / "trace.jsonl"
    require(
        (folder / "stopped.jsonl").read_bytes()
        == payload([item for item, _ in selected]),
        "different P9 selection",
    )
    with path.open("rb") as f:
        stream = map(json.loads, f)
        data = [
            validate_one(stream, i, item, row) for i, (item, row) in enumerate(selected)
        ]
        require(
            next(stream, None) == {"event": "complete", "count": len(data)}
            and next(stream, None) is None,
            "incomplete trace",
        )
    return {
        "trace_sha256": sha(path),
        "comparison_sha256": sha(assessment),
        "count": len(data),
        "independent_below_tolerance": sum(v["meets"] for v in data),
        "maxima": {
            k: max(row[k] for row in data)
            for k in (
                "systems",
                "reported_norm",
                "independent_norm",
                "residual_change",
                "state_change",
                "jacobian_change",
            )
        },
        "minima": {k: min(row[k] for row in data) for k in ("work", "multiplier")},
        "cases": data,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "terminals", "assessment", "output"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    report = inspect(a.folder, a.terminals, a.assessment)
    save(a.output, report)
    print({k: v for k, v in report.items() if k != "cases"})
