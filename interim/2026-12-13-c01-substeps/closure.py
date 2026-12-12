"""Isolated crossing-width study. Reuse the uniform 32-piece inputs and cap."""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
from uniform import ROOT, LEVELS, ROUTES, DRIVER, read, require, save, sha, binary
from assess import all_paths

PATH = "src/stages_joint_path_error.rs"
GUARD = """
        if !audit.reject && h > base/64. {
            use crate::joint_law::Status::Open;
            let reclosed = audit.old_status.iter()
                .zip(&audit.midpoint_status).zip(&audit.fine_status)
                .any(|((p,m),f)| (*p == Open && *m != Open) || (*m == Open && *f != Open));
            if reclosed {
                audit.reject = true;
                audit.closure_refinement = true;
                audit.proposed_increment = Some(h*0.5);
            }
        }
"""
MASK = """
                let open_mask = |v: &[soil_fem_3d::joint_law::Status]| {
                    assert_eq!(v.len(),32);
                    v.iter().enumerate().fold(0u32,|mask,(i,status)| {
                        if *status==soil_fem_3d::joint_law::Status::Open {mask|(1<<i)} else {mask}
                    })
                };
"""


def replace(text, key, new):
    require(text.count(key) == 1, "unexpected source token: " + key)
    return text.replace(key, new)


def prepare(base, work):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not os.environ.get("CARGO_TARGET_DIR"),
        "private build only",
    )
    meta = read(base / "build.json")
    require(meta == read(base / "report.json")["build"], "altered baseline")
    require(
        all(sha(base / name) == value for name, value in meta["compiled"].items()),
        "changed uniform sources",
    )
    work.mkdir(parents=True)
    for name in ("Cargo.toml", "Cargo.lock", "rust-toolchain.toml"):
        shutil.copyfile(base / name, work / name)
    for folder in ("src", "examples"):
        shutil.copytree(base / folder, work / folder)
    text = (work / PATH).read_text(encoding="utf-8")
    text = replace(
        text,
        "pub struct PathErrorAudit {",
        "pub struct PathErrorAudit {\n    pub closure_refinement: bool,",
    )
    text = replace(
        text,
        "let mut audit = PathErrorAudit {",
        "let mut audit = PathErrorAudit {\n            closure_refinement: false,",
    )
    key = "        let trial = if control.resolve_slip_path && !audit.reject {"
    text = replace(text, key, GUARD + key)
    (work / PATH).write_text(text, encoding="utf-8", newline="\n")
    text = (work / DRIVER).read_text(encoding="utf-8")
    key = "            let path = a.joint_path_error.as_ref().map(|e| json!({"
    text = replace(text, key, MASK + key)
    key = '"midpoint":e.midpoint_progress,"rejected":e.reject'
    value = (
        key
        + """, "closure":e.closure_refinement, "next":e.proposed_increment,
                    "masks":[open_mask(&e.old_status),open_mask(&e.midpoint_status),open_mask(&e.fine_status)]"""
    )
    (work / DRIVER).write_text(
        replace(text, key, value), encoding="utf-8", newline="\n"
    )
    subprocess.run(
        [
            "cargo",
            "build",
            "--locked",
            "--offline",
            "--release",
            "--example",
            "c01_methods",
        ],
        cwd=work,
        check=True,
    )
    meta.update(
        closure_width_ratio=1 / 64,
        baseline_sha256=sha(base / "report.json"),
        driver_sha256=sha(binary(work)),
    )
    for name in [DRIVER, PATH]:
        meta["compiled"][name] = sha(work / name)
    save(work / "build.json", meta)


def classify(row, n):
    p = row["path"]
    if not p:
        require(not row["accepted"], "missing error data")
        return 0, False
    start, middle, finish = p["masks"]
    require(all(type(i) is int and 0 <= i < 2**32 for i in p["masks"]), "open mask")
    count = ((start & ~middle) | (middle & ~finish)).bit_count()
    step = row["to"] - row["from"]
    wide = step > 1 / (64 * n)
    if row["accepted"]:
        require(not (count and wide), "accepted wide crossing")
    if p["closure"]:
        require(
            count
            and wide
            and p["next"] == step * 0.5
            and not row["accepted"]
            and p["rejected"]
            and row["rolled_back"]
            and p["event"] is None
            and p["slip"] <= p["slip_budget"]
            and p["work"] <= p["work_budget"],
            "invalid extra cutback",
        )
    return count, p["closure"]


def trace(folder, n):
    rows = list(map(json.loads, (folder / "trace.jsonl").read_bytes().splitlines()))
    accepted = refined = points = 0
    maximum = 0.0
    for i, row in enumerate(rows):
        count, extra = classify(row, n)
        if count and row["accepted"]:
            accepted += 1
            points += count
            maximum = max(maximum, row["to"] - row["from"])
        if extra:
            refined += 1
            if i + 1 < len(rows):
                nxt = rows[i + 1]
                require(
                    nxt["stage"] == row["stage"]
                    and nxt["from"] == row["from"]
                    and nxt["to"] == row["from"] + row["path"]["next"],
                    "not retried from same parent",
                )
    return dict(
        refinements=refined,
        accepted_crossings=accepted,
        point_crossings=points,
        maximum_width=maximum,
    )


def analyze(base, work):
    ref = read(base / "report.json")
    result = all_paths(work)
    require(
        result["build"]["baseline_sha256"] == sha(base / "report.json")
        and result["build"]["closure_width_ratio"] == 1 / 64,
        "unexpected baseline",
    )
    for route in ROUTES:
        for n in LEVELS:
            current = result["routes"][route]["levels"][str(n)]
            prior = ref["routes"][route]["levels"][str(n)]
            require(current["input_sha256"] == prior["input_sha256"], "changed input")
            current["crossing_audit"] = trace(work / (route + str(n)), n)
    save(work / "report.json", result)


if __name__ == "__main__":
    require(__debug__, "enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("--score", action="store_true")
    args = cli.parse_args()
    (analyze if args.score else prepare)(args.base.resolve(), args.work.resolve())
