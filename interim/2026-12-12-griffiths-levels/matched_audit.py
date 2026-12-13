"""Attribute final differences to changes at common and different accepted coordinates."""

import argparse
import gzip
import json
import shutil
import sys
from pathlib import Path

import numpy as np
from audit_level import REFERENCE as ORIGINAL_REFERENCE
from audit_level import SECANT, comparison
from matched import DIGEST, HERE, expected_files, receipt, validate, write
from secant_path import endpoint, read, require, sha

sys.path.insert(0, str(HERE.with_name("2026-12-13-slope-linear")))
from compare import events
from parent_audit import untimed
from span_audit import history

EVIDENCE = HERE / "matched-evidence"
REFERENCE = HERE / "secant-full.json"
START = 121 / 128
COMMON = 125 / 128


def measure(build, rows):
    job = receipt()
    case = EVIDENCE / "case.json"
    warm = EVIDENCE / "prefix.jsonl"
    require(
        sha(case) == job["files_sha256"]["case.json"]
        and sha(warm)
        == "040f61eea3be5a1b30fed197d686c6782dc5f6a6b54e16993b49c0606c4c2ae3"
        and sha(REFERENCE)
        == "26fd3df5f9c59a48cd567479d9c5d435bc2af8616ef188734bc144b7417795d9",
        "wrong references",
    )
    previous = read(REFERENCE)
    earlier = [
        [r["progress"] for r in previous[k]["rows"] if r["progress"] <= START]
        for k in ("original", "secant")
    ]
    require(
        len(earlier[0]) == 32 and earlier[0] == earlier[1] and earlier[0][-1] == START,
        "different accepted prefix",
    )
    origin, *body, end = rows
    require(
        build["files"] == expected_files()
        and origin
        == {
            "kind": "origin",
            "checkpoint": DIGEST,
            "progress": START,
            "settings": read(case)["settings"],
            "binary": build["binary"],
        },
        "changed source",
    )
    prefix = events(warm)
    require(
        all(
            v["sequence"] == i and v["job_id"] == job["job_id"]
            for i, v in enumerate(prefix, 983)
        ),
        "wrong first segment",
    )
    require(
        untimed(body[: len(prefix)]) == untimed([v["progress"] for v in prefix]),
        "changed common segment",
    )
    trial = history(body, "ilu0", begin=START, max_steps=1024, layout=(4860, 210204))
    expected = [
        r["progress"] for r in previous["original"]["rows"] if r["progress"] > START
    ]
    attained = [t["to"] for t in trial["attempts"] if t["accepted"]]
    require(
        len(expected) == 24
        and expected[3] == COMMON
        and end["kind"] == "outcome"
        and type(end["complete"]) is bool
        and end["accepted"] == trial["accepted"]
        and end["attempts"] == len(trial["attempts"])
        and end["progress"] == trial["progress"],
        "different ledger",
    )
    for t in trial["attempts"]:
        cap = (
            1 / 128
            if t["from"] < COMMON
            else 1 / 512
            if t["from"] < 126 / 128
            else 1 / 1024
        )
        require(1 / 4096 <= t["to"] - t["from"] <= cap, "invalid cap")
    if end["complete"]:
        require(
            end["progress"] == 1
            and end["reason"] is None
            and 0 <= end["physical"] <= 1e-8,
            "physical balance failed",
        )
    estimates = {}
    for key in ["original", "secant"]:
        tail = [r for r in previous[key]["rows"] if r["progress"] > COMMON]
        estimates[key] = [
            len(tail),
            sum(r["newton"] for r in tail),
            sum(r["gmres"] for r in tail),
        ]
    tail = [t for t in trial["attempts"] if t["from"] >= COMMON and t["accepted"]]
    estimates["matched"] = [
        len(tail),
        sum(t["corrections"] for t in tail),
        sum(t["completed_gmres_iterations"] for t in tail),
    ]
    return {
        "source": origin,
        "work_after_common_accepted_only": estimates,
        "same_accepted_coordinates": expected == attained,
        "trial": trial,
        "end": end,
        "five_percent_verdict": "indeterminate",
    }


def compare(a, b, c):
    ab = endpoint(a, b)
    ac = endpoint(a, c)
    bc = endpoint(b, c)
    ua, ub, uc = [np.asarray(s["displacement_m"]) for s in (a, b, c)]
    total = ub - ua
    matched = uc - ua
    schedule = ub - uc
    diff = float(np.linalg.norm(total))
    require(diff > 0, "no difference to explain")
    require(
        np.allclose(matched + schedule, total, rtol=0, atol=1e-18),
        "inconsistent increments",
    )
    x, y, z = ([p["last_return"] for p in s["material_states"]] for s in (a, b, c))
    changed = [i for i in range(len(x)) if x[i] != y[i]]
    return {
        "original_vs_secant": ab,
        "original_vs_matched": ac,
        "secant_vs_matched": bc,
        "displacement_norm_ratio_to_total": {
            "same_coordinates": float(np.linalg.norm(matched) / diff),
            "different_coordinates": float(np.linalg.norm(schedule) / diff),
        },
        "original_secant_changes": {
            "count": len(changed),
            "matched_agrees_with_original": sum(x[i] == z[i] for i in changed),
            "matched_agrees_with_secant": sum(y[i] == z[i] for i in changed),
            "matched_agrees_with_neither": sum(
                z[i] not in (x[i], y[i]) for i in changed
            ),
        },
    }


def samples(states, folder):
    mapping = folder / "reference-map.json"
    require(
        sha(mapping) == receipt()["files_sha256"]["reference-map.json"],
        "different depth map",
    )
    mesh = folder / "mesh.json"
    require(sha(mesh) == receipt()["files_sha256"]["mesh.json"], "changed base mesh")
    index = read(mapping)
    target = comparison.load_reference(ORIGINAL_REFERENCE)
    require(
        index == comparison.sample_nodes(read(mesh), target), "changed sample locations"
    )
    out = []
    for state in states:
        u = np.asarray(state["displacement_m"])
        out.append({d: u[ix][:, [0, 2]].tolist() for d, ix in index.items()})
    for values, path in zip(out[:2], ["xy1-ny1", SECANT], strict=True):
        require(
            values
            == json.loads(
                gzip.decompress((HERE / path / "samples.json.gz").read_bytes())
            ),
            "different reference samples",
        )
    return out[-1]


def diagnostics(c):
    reference = comparison.load_reference(ORIGINAL_REFERENCE)["displacement_xz_m"]
    level = comparison.displacement_metrics(reference, c)
    return {
        "sample_only": True,
        "independent_audit_passed": False,
        "displacement_sample_relative_L2_per_depth": level[
            "displacement_sample_relative_L2_per_depth"
        ],
        "sample_limit": level["displacement_sample_relative_L2_limit"],
        "sample_sha256": comparison.digest(c),
    }


def audit(work, original, secant, output, check):
    build = validate(work)
    data = measure(build, events(work / "trial.jsonl"))
    if data["end"]["complete"] and data["same_accepted_coordinates"]:
        state = work / "endpoint.json"
        prior = read(REFERENCE)
        require(
            sha(state) == data["end"]["endpoint"]
            and sha(original) == prior["original_result_sha256"]
            and sha(secant) == prior["diagnostic_sha256"],
            "changed state",
        )
        a, b = [read(f)["geostatic"]["last_committed"] for f in [original, secant]]
        c = read(state)
        data["comparison"] = compare(a, b, c)
        sample = samples([a, b, c], original.parent)
        data["diagnostic"] = diagnostics(sample)
        require(
            data["comparison"]["original_vs_secant"] == prior["fields"],
            "changed reference differences",
        )
    if check:
        require(read(output / "summary.json") == data, "summary changed")
        if "diagnostic" in data:
            require(
                json.loads(
                    gzip.decompress((output / "matched-xz.json.gz").read_bytes())
                )
                == sample,
                "samples changed",
            )
        for filename in ["build.json", "trial.jsonl"]:
            require(
                sha(work / filename) == sha(output / filename), "different " + filename
            )
    else:
        output.mkdir(parents=True)
        if "diagnostic" in data:
            raw = json.dumps(sample, separators=(",", ":"), allow_nan=False).encode()
            (output / "matched-xz.json.gz").write_bytes(gzip.compress(raw, mtime=0))
        for filename in ["build.json", "trial.jsonl"]:
            shutil.copyfile(work / filename, output / filename)
        write(output / "summary.json", data)
    print(data["end"], data["work_after_common_accepted_only"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("work", "original", "secant", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    audit(args.work.resolve(), args.original, args.secant, args.output, args.check)
