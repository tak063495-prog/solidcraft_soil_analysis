"""Run the observer on archived pre-trial data, then score in a separate command."""

import argparse
import gzip
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
P21 = HERE.with_name("2026-11-29-remaining-p21")
P20 = HERE.with_name("2026-11-28-remaining-p20")
P23 = HERE.with_name("2026-11-29-remaining-p23")
P7 = HERE.with_name("2026-11-26-remaining-p7")
sys.path[:0] = [str(HERE.parents[1] / "tools"), str(P21)]
from joint_slip_forecast import ClosedSlipForecast
from tangent import prepare


def records(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        return list(map(json.loads, stream))


def inputs():
    req = records(P21 / "c01/original/pretrial.jsonl.gz")
    selected = {r["attempt"] for r in req}
    parents = {}
    with gzip.open(
        P20 / "c01/original/trace.jsonl.gz", "rt", encoding="utf-8"
    ) as stream:
        for line in stream:
            if line.startswith('{"') and '"p18_parent"' in line:
                row = json.loads(line)
                if row["attempt"] in selected and 0.5625 <= row["p18_parent"] < 0.625:
                    key = row["attempt"], row["p18_parent"]
                    assert key not in parents
                    parents[key] = row["points"]
    assert len(parents) == len(req) == 101
    for r in req:
        pts = parents[r["attempt"], r["from"]]
        h = r["to"] - r["from"]
        yield (
            r["attempt"],
            r["from"],
            h,
            r["budget_m"],
            np.array([p[3] for p in pts]),
            np.array([p[2] for p in pts]),
            np.array(r["jump_rate_m"]) * h,
        )


def make_model():
    system = json.loads((P7 / "c01/original1024/input.json").read_text())[
        "joint_system"
    ]
    ctl = system["global_step_control"]["path_error"]
    assert ctl["contact_history_bisection"] and ctl["minimum_contact_substeps"] == 4
    # P23 confirmed a positive accumulated slip at all points before this band.
    with TemporaryDirectory() as d:
        operators = Path(d) / "bulk.npz"
        prepare(operators)
        with np.load(operators) as op:
            return ClosedSlipForecast(
                **op, parts=8, max_increment=system["maximum_increment_m"]
            )


def predict():
    model = make_model()
    rows = []
    for attempt, parent, h, budget, q, n, delta in inputs():
        np.testing.assert_allclose(n, model.n, rtol=0, atol=1e-14)
        fixed = model.predict(q, delta, h, correct=False)
        result = model.predict(q, delta, h)
        ratios = np.max(abs(result.error), axis=1) / budget
        # Separate displacement contributions at fixed material partition.
        shifted = model.path(result.middle.traction, delta - result.middle.jump)
        mid = (
            fixed.fine.plastic
            + fixed.middle.plastic
            - (result.middle.plastic + shifted.plastic)
        )
        end = shifted.plastic - result.fine.plastic
        coarse = result.coarse.plastic - fixed.coarse.plastic
        np.testing.assert_allclose(
            fixed.error + mid + end + coarse, result.error, rtol=0, atol=1e-19
        )
        terms = [fixed.error, mid, coarse, end, result.error]
        rows.append(
            dict(
                attempt=attempt,
                parent=parent,
                to=parent + h,
                budget_m=budget,
                predicted=np.flatnonzero(ratios > 1).tolist(),
                ratios=ratios.tolist(),
                fixed=np.max(abs(fixed.error), axis=1).tolist(),
                point0=[(term[0] / budget).tolist() for term in terms],
            )
        )
    return rows


def score(rows):
    actual = json.loads((P21 / "c01/original/forecast-score.json").read_text())
    old = records(P23 / "c01/original/pretrial-input-forecasts.jsonl.gz")
    comparisons = []
    for row, a, prev in zip(rows, actual["trials"], old, strict=True):
        for key in ("attempt", "parent", "to"):
            assert row[key] == a[key] == prev[key]
        assert row["budget_m"] == prev["budget_m"]
        np.testing.assert_allclose(
            row["fixed"], np.array(prev["ratios"]) * row["budget_m"], atol=2e-17, rtol=0
        )
        predicted = set(row["predicted"])
        observed = set(a["actual_points"])
        assert predicted == set(np.flatnonzero(np.array(row["ratios"]) > 1))
        assert bool(observed) != a["accepted"]
        comparisons.append(
            dict(
                attempt=row["attempt"],
                accepted=a["accepted"],
                predicted=sorted(predicted),
                actual=sorted(observed),
                missing=sorted(observed - predicted),
                extra=sorted(predicted - observed),
                max_abs_ratio_error=float(
                    np.max(abs(np.subtract(row["ratios"], a["actual_ratio"])))
                ),
                point0=[prev["ratios"][0], row["ratios"][0], a["actual_ratio"][0]],
            )
        )
    assert len(comparisons) == 101
    return dict(
        exact=sum(r["predicted"] == r["actual"] for r in comparisons),
        false_positive=[
            r["attempt"] for r in comparisons if r["accepted"] and r["predicted"]
        ],
        false_negative=[
            r["attempt"]
            for r in comparisons
            if not r["accepted"] and not r["predicted"]
        ],
        rejected_exact=sum(
            not r["accepted"] and r["predicted"] == r["actual"] for r in comparisons
        ),
        maximum_ratio_error=max(r["max_abs_ratio_error"] for r in comparisons),
        prior_charges=actual["charges"],
        new_path_trials=0,
        results=comparisons,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("checks require Python without -O")
    parser = argparse.ArgumentParser()
    parser.add_argument("operation", choices=["predict", "score"])
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    folder = args.directory
    path = folder / "forecasts.jsonl.gz"
    if args.operation == "predict":
        folder.mkdir(parents=True, exist_ok=True)
        result = predict()
        with (
            path.open("xb") as f,
            gzip.GzipFile(fileobj=f, mode="wb", mtime=0) as archive,
        ):
            for r in result:
                archive.write(
                    (
                        json.dumps(r, separators=(",", ":"), allow_nan=False) + "\n"
                    ).encode()
                )
    else:
        result = score(records(path))
        print({k: v for k, v in result.items() if k != "results"})
        with (folder / "score.json").open("x", encoding="utf-8", newline="\n") as f:
            print(json.dumps(result, indent=2, allow_nan=False), file=f)
