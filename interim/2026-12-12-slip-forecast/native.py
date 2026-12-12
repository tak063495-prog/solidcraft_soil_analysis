"""Run the Rust observer in isolation on all available P20 parent rows."""

import argparse
import gzip
import json
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np

from band import HERE, P7, prepare, records, make_model
from holdout import TRACE, SLIP, WORK, score, WINDOWS, verify_entry
from point_slip import grid


def inputs(directory, source=TRACE):
    root = HERE.parents[1]
    case = json.loads((P7 / "c01/original1024/input.json").read_text())
    settings = case["settings"]
    system = case["joint_system"]
    mat = system["joints"][0]["material"]
    operators = directory / "bulk.npz"
    prepare(operators)
    with np.load(operators) as op:
        static = dict(
            mesh=json.loads(
                (root / "examples/joint-water-column-tet10-mesh.json").read_text()
            ),
            configuration=system,
            stiffness=op["K"].tolist(),
            free_rows=op["P"].tolist(),
            lift=op["lift"].tolist(),
            base=settings["initial_increment"],
            minimum=settings["minimum_increment"],
        )
    (directory / "system.json").write_text(json.dumps(static))
    if source == WINDOWS:
        verify_entry(source)
        # The absolute reference is unavailable at the parent. This positive
        # marker selects history bisection and never enters a measured output.
        acc = np.ones(32)
    elif source == TRACE:
        acc = grid(1024, "accumulated")[5 * 256 + 143]
    else:
        raise ValueError("unknown trajectory")
    assert np.all(acc > 0)
    trace = []
    with (
        gzip.open(source, "rt", encoding="utf-8") as f,
        (directory / "parents.jsonl").open("x") as out,
    ):
        for line in f:
            if not line.startswith('{"') or '"p18_parent"' not in line:
                continue
            row = json.loads(line)
            points = []
            for i, (status, jump, normal, traction) in enumerate(row["points"]):
                # As in P23, translate the plastic slip and cumulative work origins
                # to the parent. Only positivity is used for the history partition.
                q = np.array(traction)
                qn = q @ normal
                shear = q - qn * np.array(normal)
                energy = 0.5 * (
                    qn**2 / mat["normal_stiffness_kpa_m"]
                    + shear @ shear / mat["tangential_stiffness_kpa_m"]
                )
                points.append(
                    dict(
                        normal=normal,
                        jump_m=jump,
                        traction_kpa=traction,
                        plastic_slip_m=[0.0] * 3,
                        accumulated_plastic_slip_m=float(acc[i]),
                        plastic_dissipation_kpa_m=0.0,
                        numerical_dissipation_kpa_m=0.0,
                        endpoint_work_kpa_m=energy,
                        status=status,
                    )
                )
            n, start, end = row["attempt"], row["p18_parent"], row["proposal"]
            print(json.dumps(dict(attempt=n, h=end - start, points=points)), file=out)
            trace.append((n, start, end))
    assert [x[0] for x in trace] == list(range(577, 1024))
    return trace


def check(exe, windows=False):
    source = WINDOWS if windows else TRACE
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        trace = inputs(directory, source)
        started = time.perf_counter()
        subprocess.run(
            [
                exe,
                directory / "system.json",
                directory / "parents.jsonl",
                directory / "output.jsonl",
            ],
            check=True,
        )
        print("elapsed", time.perf_counter() - started)
        raw = list(
            map(json.loads, (directory / "output.jsonl").read_text().splitlines())
        )
        parents = list(
            map(json.loads, (directory / "parents.jsonl").read_text().splitlines())
        )
    rows = []
    python = make_model()
    vector_diffs = []
    for (n, start, end), (attempt, result), parent in zip(
        trace, raw, parents, strict=True
    ):
        assert n == attempt
        assert (result["slip_budget_m"], result["dissipation_budget_kpa_m"]) == (
            SLIP,
            WORK,
        )
        slip = float(abs(np.array(result["slip_errors_m"])).max() / SLIP)
        work = float(abs(np.array(result["dissipation_errors_kpa_m"])).max() / WORK)
        q = np.array([s["traction_kpa"] for s in parent["points"]])
        sliding = np.array([s["status"] == "slip" for s in parent["points"]])
        h = end - start
        prediction = python.predict(q, h * python.rate(q, sliding), h)
        delta = []
        for values, ref, budget in [
            (result["slip_errors_m"], prediction.error, SLIP),
            (result["dissipation_errors_kpa_m"], prediction.work_error, WORK),
        ]:
            assert np.shape(values) == ref.shape
            delta.append(float(abs(values - ref).max() / budget))
        vector_diffs.append(delta)
        switch = result["friction_event"]
        event = [start + switch[0], switch[1]] if switch else None
        rows.append(
            dict(
                attempt=n,
                parent=start,
                to=end,
                slip=slip,
                work=work,
                event=event,
                reject=bool(max(slip, work) > 1 or event),
            )
        )
    original = records(
        HERE / ("windows-parent.jsonl.gz" if windows else "parent-only.jsonl.gz")
    )
    report = score(rows, source)
    diff = {}
    for key in ("slip", "work"):
        diff[key] = max(
            abs(x[key] - y[key]) for x, y in zip(rows, original, strict=True)
        )
    diff["signed_slip"] = max(x[0] for x in vector_diffs)
    diff["signed_work"] = max(x[1] for x in vector_diffs)
    print(diff)
    for x, y in zip(rows, original, strict=True):
        assert all(x[k] == y[k] for k in ("attempt", "parent", "to", "reject"))
        if x["event"] or y["event"]:
            assert x["event"][1] == y["event"][1]
            assert abs(x["event"][0] - y["event"][0]) < 1e-12
    assert max(diff.values()) < 1e-7
    for item in report.values():
        assert not any(
            item[k]
            for k in (
                "false_positive",
                "false_negative",
                "slip_verdict_errors",
                "work_verdict_errors",
            )
        )
        del item["rejected_or_flagged"]
    return dict(max_ratio_difference_from_python=diff, score=report)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("requires assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("executable", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("--windows", action="store_true")
    args = parser.parse_args()
    data = check(args.executable.resolve(), args.windows)
    with args.report.open("x", newline="\n") as f:
        print(json.dumps(data, indent=2, allow_nan=False), file=f)
