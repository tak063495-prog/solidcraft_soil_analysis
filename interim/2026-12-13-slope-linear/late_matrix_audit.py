"""Verify the instrumented dense-factor probe, including failed linear solves."""

import argparse
import json
import math
import re
from pathlib import Path

import late_matrix
from compare import canonical, events, load, require
from experiment import replay
from late_linear import inputs
from late_switch_audit import compare, fields
from recheck_audit import write


def read_samples(raw, final, ratio, complete):
    require(
        raw.endswith(b"\n") and 0 < final <= 3000 and (complete or final == 3000),
        "truncated or over budget",
    )
    samples = []
    for line in raw.splitlines():
        it, rel = line.split(b",")
        i, r = int(it), float(rel)
        require(math.isfinite(r) and r >= 0, "invalid sample")
        if samples:
            previous = samples[-1]
            require(previous[0] <= i <= previous[0] + 10, "gap in samples")
            if previous[0] == i:
                require(
                    i > 0
                    and i % 500 == 0
                    and previous[1] == r
                    and (len(samples) < 2 or samples[-2][0] != i),
                    "bad restart",
                )
        samples.append((i, r))
    require(
        samples[0] == (0, 1.0)
        and samples[-1] == (final, ratio)
        and (ratio <= 1e-10) == complete
        and all(r > 1e-10 for _, r in samples[:-1]),
        "inconsistent convergence",
    )
    counts = {}
    for i, r in samples:
        counts[i] = counts.get(i, 0) + 1
    require(
        all(
            counts.get(i)
            == (2 if i and i % 500 == 0 and (i < final or not complete) else 1)
            for i in range(0, final + 1, 10)
        ),
        "missing check or restart sample",
    )
    return {
        "iterations": final,
        "final": ratio,
        "complete": complete,
        "checkpoints": [
            [i, r]
            for i, r in sorted(dict(samples).items())
            if i % 500 == 0 or i == final
        ],
        "min": min(r for _, r in samples),
    }


def audit(job, work, output, verify, control, *, refined=False):
    build = inputs(work, job, refined=refined)
    direct = load(control)
    require(
        (refined or direct["binary"] == build["binary"])
        and direct["input"] == build["input"]
        and direct["matrix_rhs_sha256"] == replay.sha(work / "tenth.bin"),
        "different matrix or RHS",
    )
    trace = events(work / (late_matrix.MODE + ".jsonl"))
    original = [e["progress"] for e in events(job / "progress.jsonl")[-21:]]
    result = compare(
        trace,
        original,
        load(job / "inputs/case.json")["settings"],
        build["binary"],
        denser=True,
    )
    saved = work / (late_matrix.MODE + "-fields.json")
    if result["verdict"] == "ok":
        result["fields"] = fields(saved, result["state"])
    else:
        require(not saved.exists(), "fields on rejection")
    pairs = [
        (
            e["linear_solve"]["iterations"],
            e["linear_solve"]["true_relative_residual"],
            True,
        )
        for e in trace
        if e["kind"] == "linear_solved"
    ]
    if result["verdict"] == "gmres":
        match = re.fullmatch(
            r"GMRES iteration limit 3000; true residual=(\S+)",
            result["terminal_reason"],
        )
        require(match, "different stop")
        pairs.append((3000, float(match[1]), False))
    expected = {f"solve-{k:02}.csv" for k in range(10, len(pairs) + 1)}
    require(
        expected and {p.name for p in work.glob("solve-*.csv")} == expected,
        "missing or extra solve",
    )
    records = {}
    sources = {}
    for k, args in enumerate(pairs[9:], 10):
        file = work / f"solve-{k:02}.csv"
        raw = file.read_bytes()
        records[str(k)] = read_samples(raw, *args)
        sources[file.name + ".gz"] = raw
    if refined:
        import gzip

        from experiment import HERE

        expected_samples = gzip.decompress(
            (HERE / "refine-evidence/samples.csv.gz").read_bytes()
        )
        require(
            sources["solve-10.csv.gz"] == expected_samples,
            "different tenth solve history",
        )
        result["same_as_isolated_tenth_solve"] = True
    result["linear_checks"] = records
    result["matrix_rhs_sha256"] = direct["matrix_rhs_sha256"]
    if not verify:
        output.mkdir()
    for name, data in (("build", build), ("summary", result)):
        write(
            output / (name + ".json"),
            (json.dumps(data, indent=2, allow_nan=False) + "\n").encode(),
            verify,
        )
    for name, body in sources.items():
        write(output / name, body, verify)
    write(
        output / "trace.jsonl.gz", b"".join(canonical(e) + b"\n" for e in trace), verify
    )
    print(result["verdict"], result["linear"], records["10"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("job", "work", "output", "direct"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--refined", action="store_true")
    args = cli.parse_args()
    audit(
        args.job, args.work, args.output, args.check, args.direct, refined=args.refined
    )
