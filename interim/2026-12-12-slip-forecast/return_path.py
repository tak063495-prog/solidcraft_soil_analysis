"""Compare a completed C-01 replay to P21 without treating different trials as equivalent."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

from band import HERE, P7, P20, P21
from point_slip import states, STATUS, LEVELS

sys.path.insert(0, str(HERE.with_name("2026-11-25-remaining-p3")))
from c02_run import ref

POINT = 10
LEFT, RIGHT = 78 / 256, 79 / 256


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def decisions(stream):
    result = []
    for s in stream:
        if s.startswith("{") and "accepted" in (d := json.loads(s)):
            result.append([d["stage"], d["from"], d["to"], d["accepted"]])
    return result


def first_difference(a, b):
    for i in range(max(len(a), len(b))):
        x = a[i] if i < len(a) else None
        y = b[i] if i < len(b) else None
        if x != y:
            return dict(attempt=i + 1, replay=x, prior=y)
    return None


def check_trace(folder, n):
    actual = json.loads((folder / "result.json").read_text())
    prior = P20 / "c01/original" if n == 1024 else P7 / f"c01/original{n}"
    expected = json.loads((prior / "result.json").read_text())
    assert actual["complete"] and len(actual["stages"]) == 7
    with (folder / "trace").open() as f, gzip.open(prior / "trace.jsonl.gz", "rt") as g:
        measured, archived = decisions(f), decisions(g)
    stages = []
    for a, b in zip(actual["stages"], expected["stages"], strict=True):
        name = a["stage"]
        assert b["stage"] == name and a["last_accepted"] == 1 and a["attempts"] <= 2065
        rows = [r for r in measured if r[0] == name]
        old = [r for r in archived if r[0] == name]
        assert len(rows) == a["attempts"] and len(old) == b["attempts"]
        assert sum(r[-1] for r in rows) == a["accepted"]
        current = 0.0
        for _, start, end, accepted in rows:
            assert start == current and current < end <= 1.0
            if accepted:
                current = end
        assert current == 1.0
        stages.append(
            dict(
                stage=name,
                actual=a,
                prior=b,
                first_difference=first_difference(rows, old),
                first_acceptance_difference=first_difference(
                    [r[3] for r in rows], [r[3] for r in old]
                ),
            )
        )
    matching = measured == archived and actual["stages"] == expected["stages"]
    return dict(
        original_stage_and_verdict_match=matching,
        actual_trials=len(measured),
        prior_trials=len(archived),
        stages=stages,
    )


def local_check(law, points, times, width):
    """Reintegrate all 32 contacts on the observed sequence of accepted halves."""
    worst = np.zeros(3)
    mismatch = 0

    def vector(step, i):
        return np.array([x[i] for x in points[step]])

    for a, b in zip(times, times[1:]):
        start = vector(a, 4)
        end = vector(b, 4)
        parts = np.ceil(np.linalg.norm(end - start, axis=1) / width).astype(int)
        minimum = np.where(
            (vector(a, 2) > 0) | ((start * law.normal).sum(axis=1) > 0), 8, 4
        )
        q, flow, labels = ref.project(
            law, start, vector(a, 3), end[:, None, :], np.maximum(parts, minimum)
        )
        dq = np.max(abs(q[:, 0] - vector(b, 3)))
        ds = np.max(abs(flow[:, 0] - (vector(b, 1) - vector(a, 1))))
        # The norm of the net plastic increment cannot exceed its path length.
        excess = np.linalg.norm(flow[:, 0], axis=1) - (vector(b, 2) - vector(a, 2))
        worst = np.maximum(worst, [dq, ds, excess.max()])
        mismatch += sum(
            STATUS[i] != p[0] for i, p in zip(labels[:, 0], points[b], strict=True)
        )
    return dict(
        max_traction_difference_kpa=worst[0],
        max_slip_difference_m=worst[1],
        max_chord_excess_m=worst[2],
        status_mismatches=int(mismatch),
    )


def measure(work, n):
    folder = work / f"original-{n}"
    record = check_trace(folder, n)
    end, points = states(folder, 6)
    times = sorted(points)
    assert times[0] == 0 and times[-1] == 1 and len(times) == 1 + 2 * len(end)
    assert all(t in end for t in times[2::2])
    assert all(
        a + (c - a) * 0.5 == b
        for a, b, c in zip(times[::2][:-1], times[1::2], times[2::2], strict=True)
    )
    config = json.loads((P7 / f"c01/original{n}/input.json").read_text())[
        "joint_system"
    ]
    ctl = config["global_step_control"]["path_error"]
    assert ctl["minimum_contact_substeps"] == 4 and ctl["contact_history_bisection"]
    with np.load(work / "operators.npz") as z:
        law = SimpleNamespace(normal=z["normals"], kt=z["kt"], kn=z["kn"], mu=z["mu"])
    np.testing.assert_array_equal(law.normal[POINT], [0, 0, 1])
    for k, v in [
        ("normal_stiffness_kpa_m", law.kn),
        ("tangential_stiffness_kpa_m", law.kt),
        ("friction_coefficient", law.mu),
    ]:
        np.testing.assert_array_equal(v, config["joints"][0]["material"][k])
    local = local_check(law, points, times, config["maximum_increment_m"])
    ts = np.arange(1, 257) / 256
    original = P21 / "c01/original/return-point-differences.npz"
    with np.load(original) as archive:
        ix = np.searchsorted(archive["progress"], ts)
        np.testing.assert_array_equal(archive["progress"][ix], ts)
        old = LEVELS.index(n)
        delta = {}
        for j, key in enumerate(
            ["contact_status", "plastic_slip_native_m", "accumulated_native_m"]
        ):
            values = np.array(
                [[r[j] if j else STATUS.index(r[0]) for r in points[t]] for t in ts]
            )
            diff = values - archive[key][old, ix]
            delta[key] = (
                int(np.count_nonzero(diff)) if j == 0 else float(abs(diff).max())
            )
    selected = []
    for t in times:
        if not LEFT <= t <= RIGHT:
            continue
        flag, x, s, q, j = points[t][POINT]
        selected.append(
            dict(
                t=t,
                endpoint=t in end,
                status=flag,
                slip_m=x,
                accumulated_m=s,
                traction_kpa=q,
                jump_m=j,
            )
        )
    assert selected[0]["t"] == LEFT and selected[-1]["t"] == RIGHT
    return dict(
        level=n,
        point=POINT,
        source_sha256=sha(original),
        files_sha256={
            name: sha(folder / name)
            for name in ["trace", "samples.jsonl", "result.json"]
        },
        **record,
        accepted_return=len(end),
        return_half_endpoints=len(times) - 1,
        material_check=local,
        common_grid_differences=delta,
        window=selected,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("requires assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("work", type=Path)
    cli.add_argument("n", type=int, choices=LEVELS)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    record = measure(args.work, args.n)
    print(
        record["original_stage_and_verdict_match"],
        record["material_check"],
        record["common_grid_differences"],
    )
    with args.output.open("x", newline="\n") as f:
        print(json.dumps(record, indent=2, allow_nan=False), file=f)
