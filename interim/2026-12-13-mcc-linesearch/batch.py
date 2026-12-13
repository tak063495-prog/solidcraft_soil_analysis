"""Run fixed subdivisions on the immutable, normalized P9 material inputs."""

import argparse
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIOR = HERE.with_name("2026-12-12-mcc-point-trace")
sys.path.insert(0, str(PRIOR))
from replay import encode, requests

LEVELS = (1, 2, 4, 8, 16, 32, 64)
STRESS = "effective_stress_compression_positive_kpa"
PLASTIC = "plastic_strain_compression_positive"
PC = "preconsolidation_pressure_kpa"
ORDER = "tangent_column_major"
PINNED = "aa9b2277b95116d5821df1a82af7b015497ee0a896c56f04fe1916a934633829"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def save(path, value):
    with path.open("x", encoding="utf8", newline="\n") as out:
        print(json.dumps(value, indent=2, allow_nan=False), file=out)


def inputs():
    require(__debug__, "enable Python assertions for P9 validation")
    calls = list(requests())
    require(
        len(calls) == 848 and sum(err is not None for _, err in calls) == 112,
        "different inputs",
    )
    return calls


def validate(item, row, *, primal=False):
    if row["error"] is not None:
        require(
            isinstance(row["error"], str)
            and row["error"]
            and "update" not in row
            and ORDER not in row,
            "invalid failure",
        )
        return None
    u = row["update"]
    require(
        type(u["substeps"]) is int
        and u["substeps"] == item["count"]
        and type(u["plastic_substeps"]) is int
        and 0 <= u["plastic_substeps"] <= item["count"],
        "different substeps",
    )
    s = u["state"]
    v = 1 + s["void_ratio"]
    pc = s[PC]
    sigma = s[STRESS]
    tangent = [] if primal else row[ORDER]
    require(
        len(sigma) == len(s[PLASTIC]) == 6
        and (ORDER not in row if primal else len(tangent) == 36)
        and all(math.isfinite(x) for x in [v, pc, *sigma, *s[PLASTIC], *tangent]),
        "invalid state or tangent",
    )
    p = math.fsum(sigma[:3]) / 3
    require(p > 0 and pc > 0 and v > 1, "inadmissible state")
    q2 = 1.5 * math.fsum((x - p) ** 2 for x in sigma[:3]) + 3 * math.fsum(
        x * x for x in sigma[3:]
    )
    y = q2 / (pc * item["law"]["critical_state_m"]) ** 2 + (p / pc) * (p / pc - 1)
    require(math.isfinite(y) and y <= 1e-8, "outside yield surface")
    expected = (1 + item["state"]["void_ratio"]) * math.exp(
        -math.fsum(item["strain"][:3])
    )
    dv = abs(v / expected - 1)
    require(dv <= 1e-12, "inconsistent volume")
    return {"yield": y, "volume_error": dv, "p_over_pc": p / pc}


def check(cases, raw):
    require(raw.endswith(b"\n"), "incomplete output")
    rows = raw.splitlines()
    require(len(cases) == len(rows), "lost calls")
    result = []
    for i, (item, line) in enumerate(zip(cases, rows, strict=True)):
        row = json.loads(line)
        require(
            row["event"] == "end" and type(row["index"]) is int and row["index"] == i,
            "reordered calls",
        )
        validate(item, row)
        result.append(row)
    return result


def run(exe, cases):
    payload = "".join(encode(c) + "\n" for c in cases).encode()
    raw = subprocess.check_output([exe], input=payload)
    raw = (
        b"\n".join(raw.splitlines(keepends=False)) + b"\n"
        if raw.endswith(b"\n")
        else raw
    )
    return raw, hashlib.sha256(payload).hexdigest()


def scaled(calls, factor):
    require(factor in LEVELS, "unplanned factor")
    return [dict(item, count=item["count"] * factor) for item, _ in calls]


def main(exe, out):
    digest = sha(exe)
    calls = inputs()
    out.mkdir(parents=True)
    metadata = {"binary": digest, "levels": {}}
    for factor in LEVELS:
        cases = scaled(calls, factor)
        raw, request_sha = run(exe, cases)
        path = out / f"level-{factor}.jsonl"
        with path.open("xb") as stream:
            stream.write(raw)
        rows = check(cases, raw)
        if factor == 1:
            require(
                sha(path) == PINNED
                and [err for _, err in calls] == [r["error"] for r in rows],
                "baseline output changed",
            )
        require(sha(exe) == digest, "binary changed")
        errors = sum(r["error"] is not None for r in rows)
        metadata["levels"][str(factor)] = {
            "inputs": request_sha,
            "outputs": sha(path),
            "errors": errors,
        }
        print(factor, len(rows), errors, flush=True)
    save(out / "manifest.json", metadata)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("exe", type=Path)
    cli.add_argument("directory", type=Path)
    args = cli.parse_args()
    main(args.exe.resolve(), args.directory.resolve())
