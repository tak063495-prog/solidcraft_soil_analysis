"""Independently difference the two recovered point-351 responses at fixed partitions."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from entry import HERE, INTERIM
from terminal_trace import TRIALS, local_inputs

sys.path.insert(0, str(INTERIM / "2026-12-13-mcc-linesearch"))
from batch import ORDER, STRESS, require, save, sha, validate
from stencil import MIXED, RADIUS, derivative, errors, fourth, moved
from tangents import WIDTHS, perturbed, receive

ARCHIVE = HERE / "evidence/terminal-partitions.json"
OUT = HERE / "evidence/terminal-tangents.json"
EXPECTED = "7e2c964f35fe03059b824be05fe2dbef98346a0eace22f5d5ea9354eedf1ec7d"
PROBE = "6477f44ed4e1940cda0dad506f7df12d5697823daeb5e65d161dc7957e0579f5"
FACTORS = (32, 256)
DIRECTIONS = {"axis": np.eye(6), "mixed": MIXED}
STEPS = (*WIDTHS, RADIUS / 2)


def centers(levels):
    require(sha(ARCHIVE) == EXPECTED, "wrong selection report")
    old = json.loads(ARCHIVE.read_bytes())
    inputs = local_inputs()
    items = []
    records = []
    for f in FACTORS:
        file = levels / f"other-{f}.jsonl"
        require(sha(file) == old["fixed"][str(f)]["outputs"], "different fixed output")
        lines = file.read_bytes().splitlines()
        require(len(lines) == 2 * 1296, "wrong group length")
        for j, (trial, point, summary) in enumerate(
            zip(TRIALS, inputs, old["groups"], strict=True)
        ):
            (failure,) = summary["original_failures"]
            require(
                trial == point["trial"] == summary["trial"]
                and failure["point"] == 351
                and failure["factor"] == FACTORS[0]
                and failure["initial"] == 1
                and old["reference_factor"] == FACTORS[1],
                "wrong point or count",
            )
            q = point["request"]
            item = dict(q, count=f, id=f"{q['id']}/fixed-{f}")
            i = j * 1296 + 351
            row = json.loads(lines[i])
            require(
                row["index"] == i
                and row["event"] == "end"
                and validate(item, row) is not None,
                "missing tangent",
            )
            records.append(row)
            items.append(item)
    return items, records


def endpoints(samples, rows, center):
    require(len(samples) == len(rows) == 12, "incomplete difference")
    problems = {}
    values = []
    for item, row in zip(samples, rows, strict=True):
        if validate(item, row, primal=True) is None:
            problems[item["id"]] = row["error"]
        elif center["update"]["plastic_substeps"] != row["update"]["plastic_substeps"]:
            problems[item["id"]] = "changed plastic count"
        else:
            values.append(row["update"]["state"][STRESS])
    return {"problems": problems} if problems else {"stress": values}


def score(item, analytic, estimate):
    if estimate is None:
        return {"passed": False, "evaluated": False}
    diff = errors([(item, None)], estimate, analytic)
    return {
        "evaluated": True,
        "passed": diff["both"] == 1,
        "component": diff["max_element"]["value"],
        "frobenius": diff["max_relative_frobenius"]["value"],
    }


def estimates(obs):
    require(RADIUS == WIDTHS[0] and list(obs) == list(DIRECTIONS), "wrong bases")
    results = {}
    for name, basis in DIRECTIONS.items():
        series = obs[name]
        require(list(series) == list(map(str, STEPS)), "wrong widths")
        tables = {}
        for h in STEPS:
            record = series[str(h)]
            if "problems" in record:
                require(
                    set(record) == {"problems"} and record["problems"],
                    "invalid failure",
                )
                tables[h] = None
            else:
                values = np.asarray(record["stress"])
                require(
                    values.shape == (12, 6) and np.isfinite(values).all(),
                    "wrong stress samples",
                )
                tables[h] = derivative(values.reshape(1, 6, 2, 6), h, basis)
        outer, inner = tables[RADIUS], tables[RADIUS / 2]
        d4 = None if outer is None or inner is None else fourth(outer, inner)
        results[name] = {
            **{str(h): v for h, v in tables.items()},
            "fourth": d4,
        }
    return results


def assess(item, tangent, obs):
    matrix = np.asarray(tangent).reshape(1, 6, 6)
    return {
        name: {k: score(item, matrix, v) for k, v in tables.items()}
        for name, tables in estimates(obs).items()
    }


def audit(levels, work, exe=None):
    items, records = centers(levels)
    if exe is not None:
        require(sha(exe) == PROBE, "wrong primal probe")
        work.mkdir()
    checks = {}

    def run(tag, samples):
        if exe is not None:
            require(
                sha(exe) == PROBE and not (work / "stop").exists(),
                "stop or wrong probe",
            )
        raw, checks[tag] = receive(work / f"{tag}.jsonl", samples, "--primal", exe)
        require(exe is None or sha(exe) == PROBE, "probe changed")
        return raw

    baseline = run("centers", items)
    cases = []
    for item, row, ref in zip(items, baseline, records, strict=True):
        require(
            validate(item, row, primal=True) is not None
            and row["update"] == ref["update"],
            "different center",
        )
        cases.append(
            {
                "id": item["id"],
                "factor": item["count"],
                "plastic": row["update"]["plastic_substeps"],
                "tangent": ref[ORDER],
                "measurements": {},
            }
        )
    for name in DIRECTIONS:
        generator = perturbed if name == "axis" else moved
        for h in STEPS:
            samples = list(generator(items, h))
            rows = run(f"{name}-{h}", samples)
            for j, (ref, case) in enumerate(zip(records, cases, strict=True)):
                ix = slice(12 * j, 12 * (j + 1))
                case["measurements"].setdefault(name, {})[str(h)] = endpoints(
                    samples[ix], rows[ix], ref
                )
    for case, item in zip(cases, items, strict=True):
        case["errors"] = assess(item, case["tangent"], case["measurements"])
    return {
        "global_trials_added": 0,
        "selection_sha256": EXPECTED,
        "primal_sha256": PROBE,
        "calls": len(items) * (1 + len(STEPS) * 12 * len(DIRECTIONS)),
        "checks": checks,
        "cases": cases,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("levels", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("--output", type=Path, default=OUT)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--run", type=Path)
    mode.add_argument("--check", action="store_true")
    args = p.parse_args()
    if args.run and args.output.exists():
        p.error("use a new output")
    report = audit(args.levels, args.work, args.run)
    if args.check:
        require(
            report == json.loads(args.output.read_bytes()),
            "different terminal tangents",
        )
    else:
        save(args.output, report)
    for case in report["cases"]:
        for name, d in case["errors"].items():
            print(
                case["id"].split("/")[2],
                case["factor"],
                name,
                [(h, v["passed"]) for h, v in d.items()],
            )
