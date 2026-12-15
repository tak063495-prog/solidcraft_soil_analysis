"""Offline view of terminal point 351's saved analytical and differenced tangents."""

import argparse
import base64
import csv
import io
import json

import numpy as np
from terminal_tangents import (
    DIRECTIONS,
    FACTORS,
    HERE,
    OUT,
    TRIALS,
    assess,
    estimates,
    local_inputs,
    require,
    sha,
)

PAGE = HERE / "terminal-tangents.html"
TEMPLATE = HERE / "terminal-tangents.template.html"
DIGEST = "95b160ef49354d3a344d266d01095cab94cf10ffd7635bd5e735a679a8c75396"
AXES = ["xx", "yy", "zz", "xy", "yz", "zx"]
METHODS = ["2e-07", "1e-07", "2e-08", "2e-09", "2e-10", "fourth"]
HEADER = [
    "trial",
    "substeps",
    "basis",
    "method",
    "strain",
    "stress",
    "analytic",
    "difference_estimate",
    "scaled_component_error",
    "max_component_error",
    "relative_frobenius_error",
    "passed",
]


def catalog():
    require(sha(OUT) == DIGEST, "wrong tangent archive")
    evidence = json.loads(OUT.read_bytes())
    inputs = local_inputs()
    data = []
    require(
        len(evidence["cases"]) == 4 and evidence["global_trials_added"] == 0,
        "wrong trials",
    )
    for j, case in enumerate(evidence["cases"]):
        trial = TRIALS[j % 2]
        q = inputs[j % 2]["request"]
        factor = FACTORS[j // 2]
        require(
            case["factor"] == factor == case["plastic"]
            and case["id"] == f"{q['id']}/fixed-{factor}"
            and inputs[j % 2]["physical_stress_exponent"] == -3670,
            "different center",
        )
        actual = assess(q, case["tangent"], case["measurements"])
        require(actual == case["errors"], "different finite differences")
        for basis, tables in estimates(case["measurements"]).items():
            for method in METHODS:
                score = actual[basis][method]
                require(score["evaluated"], "missing stress evaluation")
                computed = tables[method].ravel()
                err = abs(computed - case["tangent"]) / (1 + abs(computed))
                require(
                    float(err.max()) == score["component"] and np.isfinite(err).all(),
                    "wrong maximum",
                )
                data.append(
                    {
                        "trial": trial,
                        "count": factor,
                        "basis": basis,
                        "method": method,
                        "analytic": case["tangent"],
                        "estimate": computed.tolist(),
                        "errors": err.tolist(),
                        "max": score["component"],
                        "norm": score["frobenius"],
                        "passed": score["passed"],
                    }
                )
    require(
        len(data) == len(FACTORS) * len(TRIALS) * len(DIRECTIONS) * len(METHODS),
        "wrong row count",
    )
    return {"axes": AXES, "methods": METHODS, "rows": data}


def spreadsheet(data):
    csvfile = io.StringIO(newline="")
    out = csv.writer(csvfile)
    out.writerow(HEADER)
    for r in data["rows"]:
        for i, (v, d, e) in enumerate(
            zip(r["analytic"], r["estimate"], r["errors"], strict=True)
        ):
            out.writerow(
                [
                    r["trial"],
                    r["count"],
                    r["basis"],
                    r["method"],
                    AXES[i // 6],
                    AXES[i % 6],
                    v,
                    d,
                    e,
                    r["max"],
                    r["norm"],
                    int(r["passed"]),
                ]
            )
    return csvfile.getvalue().encode("ascii")


def render(data):
    template = TEMPLATE.read_text(encoding="utf8")
    raw = json.dumps(data, allow_nan=False, separators=(",", ":"))
    require(
        template.count("@@DATA@@") == template.count("@@CSV@@") == 1 and "<" not in raw,
        "unsafe template",
    )
    return (
        template.replace("@@DATA@@", raw)
        .replace("@@CSV@@", base64.b64encode(spreadsheet(data)).decode())
        .encode()
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    page = render(catalog())
    if args.check:
        require(PAGE.read_bytes() == page, "different tangent comparison")
    else:
        with PAGE.open("xb") as out:
            out.write(page)
