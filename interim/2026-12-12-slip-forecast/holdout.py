"""Forecast from the raw P18 parent and proposed width only. Band 10 is a separate check."""

import gzip
import hashlib
import argparse
import json
from pathlib import Path

import numpy as np
from band import make_model, P20, records

TRACE = P20 / "c01/original/trace.jsonl.gz"
BASE = 1 / 1024
GUARD = BASE / 64
SLIP = BASE**2 * 1e-4
WORK = BASE**2 * 1e-2


WINDOWS = Path(__file__).resolve().parent / "windows-trace.jsonl.gz"


def verify_entry(trace):
    """Bind the extra trace to the completed solve and check its history split."""
    reference = json.loads(WINDOWS.with_name("return-1024.json").read_bytes())
    with gzip.open(trace, "rb") as f:
        if (
            hashlib.file_digest(f, "sha256").hexdigest()
            != reference["files_sha256"]["trace"]
        ):
            raise ValueError("trace does not match the Windows replay")
    with gzip.open(trace, "rt", encoding="utf-8") as f:
        first = next(json.loads(line) for line in f if line.startswith('{"labels":'))
    # Status::Slip requires a strictly positive increment of accumulated slip.
    # No contact is removed in this reload. Only that positive flag is needed.
    require_entry(first)


def require_entry(first):
    if first["span"] != [0.0, BASE / 2, BASE] or first["labels"][0] != ["slip"] * 32:
        raise ValueError("positive prior slip not established at reload entry")


def predict(trace=TRACE):
    model = make_model()
    rows = []
    with gzip.open(trace, "rt", encoding="utf-8") as f:
        for line in f:
            if not line.startswith('{"') or '"p18_parent"' not in line:
                continue
            r = json.loads(line)
            number = r["attempt"]
            start, end = r["p18_parent"], r["proposal"]
            h = end - start
            flag, _, n, q = zip(*r["points"], strict=True)
            assert set(flag) <= {"stick", "slip"}
            np.testing.assert_allclose(n, model.n, rtol=0, atol=1e-14)
            sliding = np.array(flag) == "slip"
            delta = h * model.rate(q, sliding)
            result = model.predict(q, delta, h)
            slip = float(abs(result.error).max() / SLIP)
            work = float(abs(result.work_error).max() / WORK)
            switch = model.first_event(q, sliding, result, h, GUARD)
            event = [start + switch[0], switch[1]] if switch else None
            rows.append(
                dict(
                    attempt=number,
                    parent=start,
                    to=end,
                    slip=slip,
                    work=work,
                    event=event,
                    reject=bool(max(slip, work) > 1 or event),
                )
            )
    assert [r["attempt"] for r in rows] == list(range(577, 1024))
    return rows


def score(rows, trace=TRACE):
    with gzip.open(trace, "rt", encoding="utf-8") as f:
        trials = [
            json.loads(s) for s in f if s.startswith('{"') and '"stage":"reload"' in s
        ]
    assert len(trials) == 1783
    assert [r["attempt"] for r in rows] == list(range(577, 1024))
    result = {}
    for band, segment in ((9, rows[:101]), (10, rows[101:])):
        changes = []
        for r in segment:
            n = r["attempt"]
            a = trials[n - 1]
            assert (r["parent"], r["to"]) == (a["from"], a["to"])
            audit = a["audit"]
            assert (audit["slip_budget"], audit["work_budget"]) == (SLIP, WORK)
            slip = audit["max_slip"] / SLIP
            work = audit["max_work"] / WORK
            event = audit["event"]
            assert a["accepted"] == bool(max(slip, work) <= 1 and event is None)
            assert r["reject"] == bool(max(r["slip"], r["work"]) > 1 or r["event"])
            changes.append(
                dict(
                    attempt=n,
                    rejected=not a["accepted"],
                    predicted=r["reject"],
                    slip=[r["slip"], slip],
                    work=[r["work"], work],
                    event=[r["event"], event],
                )
            )

        def missed(key):
            return [c["attempt"] for c in changes if (c[key][0] > 1) != (c[key][1] > 1)]

        def worst(key):
            return max(abs(c[key][0] - c[key][1]) for c in changes)

        result[band] = dict(
            count=len(changes),
            rejected=sum(c["rejected"] for c in changes),
            false_positive=[
                c["attempt"] for c in changes if c["predicted"] and not c["rejected"]
            ],
            false_negative=[
                c["attempt"] for c in changes if c["rejected"] and not c["predicted"]
            ],
            slip_verdict_errors=missed("slip"),
            work_verdict_errors=missed("work"),
            max_slip_ratio_error=worst("slip"),
            max_work_ratio_error=worst("work"),
            events=[c for c in changes if any(c["event"])],
            rejected_or_flagged=[c for c in changes if c["rejected"] or c["predicted"]],
        )
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("requires assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("operation", choices=["predict", "score"])
    parser.add_argument("directory", type=Path)
    parser.add_argument("--windows", action="store_true")
    args = parser.parse_args()
    trace = WINDOWS if args.windows else TRACE
    if args.windows:
        verify_entry(trace)
    path = args.directory / (
        "windows-parent.jsonl.gz" if args.windows else "parent-only.jsonl.gz"
    )
    if args.operation == "predict":
        args.directory.mkdir(parents=True, exist_ok=True)
        rows = predict(trace)
        with (
            path.open("xb") as f,
            gzip.GzipFile(fileobj=f, mode="wb", mtime=0) as archive,
        ):
            for r in rows:
                archive.write(
                    (
                        json.dumps(r, separators=(",", ":"), allow_nan=False) + "\n"
                    ).encode()
                )
    else:
        result = score(records(path), trace)
        for b, m in result.items():
            print(b, {k: v for k, v in m.items() if k != "rejected_or_flagged"})
        with (
            args.directory
            / ("windows-score.json" if args.windows else "independent-score.json")
        ).open("x", encoding="utf-8", newline="\n") as f:
            print(json.dumps(result, indent=2, allow_nan=False), file=f)
