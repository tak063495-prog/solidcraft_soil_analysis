"""Replay the earlier P9 material calls without any global solve or parent update."""

import argparse
from collections import Counter
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P9 = HERE.with_name("2026-11-26-remaining-p9") / "nc/point-inputs.jsonl.gz"
SHA = "664309517de5c29753755650f01e60ad78ddb11b05b9b5d8f4fd7f98da89b979"
sys.path.insert(0, str(HERE.with_name("2026-11-28-remaining-p15")))
import schur


def requests():
    assert hashlib.sha256(P9.read_bytes()).hexdigest() == SHA
    with gzip.open(P9, "rt", encoding="utf-8") as f:
        for i, line in enumerate(f):
            row = json.loads(line)
            request = row["input"]
            observed = row["observation"]["result"]
            state = request["state"]
            exponent = state.pop("stress_exponent")
            pc = state["preconsolidation_pressure_kpa"]
            shift = -math.floor(math.log2(pc))
            assert observed["mode"] == "homogeneous" and shift == observed["shift"]
            state["preconsolidation_pressure_kpa"] = math.ldexp(pc, shift)
            assert state["preconsolidation_pressure_kpa"] == observed["pc"]
            key = "effective_stress_compression_positive_kpa"
            state[key] = [math.ldexp(x, shift) for x in state[key]]
            request["id"] = (
                f"p9/{i}/{row['trial']}/{row['evaluation']}/{exponent}/{shift}"
            )
            yield request, observed["reason"]


def encode(obj):
    return json.dumps(obj, separators=(",", ":"), allow_nan=False)


def verify(stream):
    return verify_batch(stream, requests(), 848, SHA)


def verify_batch(stream, pairs, expected_count, source_sha256, *, tolerance=1e-12):
    """Check one material trace against the independently prepared input rows."""
    if not __debug__ or expected_count < 1:
        raise ValueError("trace checks require normal Python and a nonempty batch")
    if not 0 < tolerance <= 1e-12:
        raise ValueError("trace criterion must be at least as strict as the original")
    groups = Counter()
    direction_checks = Counter()
    mismatches = []
    failures = []
    worst = {}
    smallest = None
    for i, (expected, error) in enumerate(pairs):
        first = next(stream)
        assert first["event"] == "begin" and first["index"] == i
        assert first["point"] == expected["point"] and first["id"] == expected["id"]
        assert first["input"] == expected
        assert hashlib.sha256(encode(expected).encode()).hexdigest() == first["sha256"]
        point = str(first["point"])
        # Tracked::from_state stores log(specific volume). State::values
        # reconstructs it on observation, including the binary64 round trip.
        state = expected["state"].copy()
        state["void_ratio"] = math.exp(math.log(1.0 + state["void_ratio"])) - 1.0
        system = None
        step = -1
        candidate = None
        status = "start"
        negative = 0
        attempts = 0
        for event in stream:
            topic = event["event"]
            if topic == "end":
                assert event["index"] == i
                if event["error"] != error:
                    mismatches.append(
                        dict(id=expected["id"], reference=error, actual=event["error"])
                    )
                if event["error"] is None:
                    assert status == "step_end" and step + 1 == expected["count"]
                    assert len(event["tangent_column_major"]) == 36
                    assert event["update"]["state"] == state
                    groups[point + "_success"] += 1
                else:
                    assert status == "rejected" and attempts == 30
                    groups[point + "_failure"] += 1
                    failures.append(
                        dict(
                            id=expected["id"],
                            point=int(point),
                            iteration=system["iteration"],
                            negative_multiplier=negative,
                            attempts=attempts,
                            first_multiplier_direction=first_direction,
                            final_multiplier_direction=float(dx[-1]),
                            reason=event["error"],
                        )
                    )
                break
            if topic == "substep":
                assert status in ("start", "step_end")
                step += 1
                assert event["index"] == step
                assert event["state"] == state
                np.testing.assert_array_equal(
                    event["strain"], np.array(expected["strain"]) / expected["count"]
                )
                status = "step"
            elif topic == "plastic_start":
                assert status == "step"
                status = "newton"
            elif topic == "system":
                assert status in ("newton", "accepted")
                assert event["iteration"] == (
                    0 if status == "newton" else system["iteration"] + 1
                )
                if status == "accepted":
                    assert event["x"] == candidate.tolist()
                system = event
                residual = np.array(event["residual"])
                x = np.array(event["x"])
                J = np.array(event["jacobian_column_major"]).reshape((8, 8), order="F")
                norm = event["residual_norm"]
                assert math.isclose(
                    norm, math.sqrt(math.fsum(y * y for y in residual)), rel_tol=2e-15
                )
                assert np.isfinite(x).all() and np.isfinite(J).all()
                assert event["converged"] == (norm < tolerance)
                status = "converged" if event["converged"] else "solve"
            elif topic == "direction":
                assert status == "solve" and event["iteration"] == system["iteration"]
                dx = np.array(event["correction"])
                if event["iteration"] == 0:
                    first_direction = float(dx[-1])
                # Independent block elimination and single residual refinement.
                # Neither direction is fed back to the solver.
                fix = np.linalg.solve(
                    J,
                    [
                        -float(schur.F(v) + schur.dot(a, dx))
                        for v, a in zip(residual, J, strict=True)
                    ],
                )
                refined = float(dx[-1] + fix[-1])
                if dx[-1] != 0 and refined != 0:
                    result = schur.inspect(J, residual, float(dx[-1]), refined)[
                        "variants"
                    ]["both"]
                    direction_checks[
                        "native_agree" if result["passes"] else "native_disagree"
                    ] += 1
                    ok = abs(result["direction"] - refined) <= 1e-14 + 5e-9 * abs(
                        refined
                    )
                    direction_checks["refined_agree" if ok else "refined_disagree"] += 1
                    denom = result["denominator"]
                    if smallest is None or abs(denom) < abs(smallest["value"]):
                        smallest = dict(
                            value=denom,
                            id=expected["id"],
                            step=step,
                            iteration=event["iteration"],
                        )
                    for name, value in (
                        ("native", float(dx[-1])),
                        ("refined", refined),
                    ):
                        ratio = abs(result["direction"] - value) / (
                            1e-14 + 5e-9 * abs(value)
                        )
                        if name not in worst or ratio > worst[name]["ratio"]:
                            worst[name] = dict(
                                id=expected["id"],
                                step=step,
                                iteration=event["iteration"],
                                ratio=ratio,
                                lu=value,
                                schur=result["direction"],
                                denominator=denom,
                            )
                else:
                    direction_checks["zero"] += 1
                status = "search"
                attempts = negative = 0
            elif topic == "candidate":
                assert status in ("search", "rejected")
                assert (
                    event["iteration"] == system["iteration"]
                    and event["attempt"] == attempts
                )
                assert event["alpha"] == math.ldexp(1.0, -attempts)
                attempts += 1
                candidate = x + dx * event["alpha"]
                np.testing.assert_array_equal(event["x"], candidate)
                valid = (
                    abs(candidate[6]) < 100
                    and candidate[7] >= 0
                    and sum(candidate[:3]) > 0
                )
                negative += int(candidate[7] < 0)
                assert (event["residual_norm"] is not None) == valid
                assert event["accepted"] == bool(
                    valid and event["residual_norm"] < norm
                )
                status = "accepted" if event["accepted"] else "rejected"
            elif topic == "substep_end":
                assert status in ("step", "converged")
                assert event["index"] == step and event["yielded"] == (
                    status == "converged"
                )
                state = event["state"]
                status = "step_end"
            else:
                raise ValueError(topic)
        else:
            raise ValueError("incomplete material trace")
    assert next(stream) == {"event": "complete", "count": expected_count}
    assert next(stream, None) is None and sum(groups.values()) == expected_count
    return dict(
        source_sha256=source_sha256,
        calls=sum(groups.values()),
        groups=dict(groups),
        outcome_mismatches=mismatches,
        directions=dict(direction_checks),
        max_error_over_allowance=worst,
        smallest_absolute_denominator=smallest,
        line_search_stops=failures,
        global_trials_added=0,
        p20_missing_parents_recovered=0,
    )


def main():
    if not __debug__:
        raise SystemExit("checks require normal Python execution")
    cli = argparse.ArgumentParser()
    cli.add_argument("exe", type=Path)
    cli.add_argument("directory", type=Path)
    cli.add_argument("--audit-only", action="store_true")
    cli.add_argument("--baseline", type=Path, required=True)
    args = cli.parse_args()
    work = args.directory
    source = work / "point-input.jsonl"
    trace = work / "point-trace.jsonl"
    if not args.audit_only:
        work.mkdir(parents=True, exist_ok=False)
        with source.open("x", encoding="utf-8", newline="\n") as f:
            for req, _ in requests():
                print(encode(req), file=f)
        subprocess.run([args.exe.resolve(), source, trace], check=True)
    with trace.open(encoding="utf-8") as f:
        results = verify(map(json.loads, f))
    with source.open("rb") as inputs:
        baseline = subprocess.check_output(
            [args.baseline.resolve()], stdin=inputs
        ).splitlines()
    with trace.open("rb") as f:
        terminal = [
            row.rstrip(b"\r\n") for row in f if json.loads(row)["event"] == "end"
        ]
    assert len(terminal) == 848 and terminal == baseline, (
        "terminal rows differ from unmodified solver"
    )
    results["byte_identical_terminal_rows"] = len(terminal)
    results["terminal_rows_sha256"] = hashlib.sha256(
        b"\n".join(terminal) + b"\n"
    ).hexdigest()
    path = work / "measurements.json"
    if args.audit_only and path.exists():
        assert json.loads(path.read_text()) == results
    else:
        with path.open("x", encoding="utf-8", newline="\n") as f:
            print(json.dumps(results, indent=2, allow_nan=False), file=f)
    print(
        results["groups"],
        results["directions"],
        "outcome mismatches",
        len(results["outcome_mismatches"]),
    )
    if results["outcome_mismatches"] or results["directions"] != {
        "native_agree": 4674,
        "refined_agree": 4674,
    }:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
