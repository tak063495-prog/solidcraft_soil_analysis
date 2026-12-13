"""Audit saved Rust and Python CI inventories against fresh target discovery."""

import argparse
import hashlib
import json
import math
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
import run_ci_python_evidence_shards as python
import run_ci_rust_tests as rust


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def checked(folder, group, check, *args):
    language = group.split("-")[0]
    raw = folder / (language + "-test-inventory.json")
    log = folder / (language + "-tests.log")
    row = json.loads(raw.read_bytes())
    require(
        row["group"] == group and row["executed"] is True and row["exit_code"] == 0,
        f"{group} did not succeed",
    )
    passed = check(row, log.read_text(encoding="utf-8"), *args)
    return {"passed": passed, "inventory_sha256": sha(raw), "log_sha256": sha(log)}


def check_rust(row, log, shards):
    group = row["group"]
    require(
        row["integration_target_shards"] == shards
        and row["integration_targets_total"] == sum(map(len, shards.values())),
        "Rust partition",
    )
    require(row["commands"] == rust.commands(group, shards), "Cargo commands")
    if group == "rust-core":
        require(
            len(re.findall(r"^ +Running unittests ", log, re.MULTILINE)) == 2
            and re.search(r"^ +Doc-tests soil_fem_3d$", log, re.MULTILINE),
            "missing lib, bin or docs",
        )
        expected = 3
    else:
        targets = re.findall(r"^ +Running tests[/\\]([^/\\ ]+)\.rs ", log, re.MULTILINE)
        require(sorted(targets) == sorted(shards[group]), "executed Cargo targets")
        expected = len(targets)
    records = row["test_results"]
    counts = [
        int(n)
        for n in re.findall(
            r"^test result: ok\. (\d+) passed; 0 failed; 0 ignored; 0 measured; 0 filtered out;",
            log,
            re.MULTILINE,
        )
    ]
    require(
        len(records) == len(counts) == expected and sum(counts) > 0,
        "missing Rust results",
    )
    for result, n in zip(records, counts, strict=True):
        require(
            result
            == {
                "result": "ok",
                "passed": n,
                "failed": 0,
                "ignored": 0,
                "measured": 0,
                "filtered_out": 0,
            },
            "Rust log mismatch",
        )
    require(
        len(re.findall(r"^test result:", log, re.MULTILINE)) == expected,
        "extra Rust results",
    )
    return sum(counts)


def check_python(row, log, groups):
    names = groups[row["group"]]
    discovered = sorted(t for ids in groups.values() for t in ids)
    require(
        row["all_discovered_tests_partitioned_exactly_once"] is True
        and row["all_group_test_ids"] == groups,
        "Python partition",
    )
    require(
        sorted(row["discovered_test_ids"]) == discovered
        and row["discovered_total"] == len(discovered) == len(set(discovered)),
        "Python discovery",
    )
    require(row["tests_run"] == row["assigned_total"] == len(names) > 0, "Python count")
    actual = row["test_elapsed_seconds"]
    require(
        sorted(actual) == sorted(names)
        and all(math.isfinite(v) and v >= 0 for v in actual.values()),
        "executed Python IDs",
    )
    require(
        all(
            row[k] == 0
            for k in (
                "failures",
                "errors",
                "skipped",
                "expected_failures",
                "unexpected_successes",
            )
        ),
        "unpassed Python tests",
    )
    require(
        re.search(
            rf"^Ran {len(names)} tests? in [0-9.]+s\s+OK\s*\Z", log, re.MULTILINE
        ),
        "Python log mismatch",
    )
    return len(names)


def rust_groups():
    meta = json.loads(
        subprocess.check_output(
            [
                "cargo",
                "metadata",
                "--locked",
                "--offline",
                "--no-deps",
                "--format-version",
                "1",
            ],
            cwd=ROOT,
        )
    )
    (package,) = [
        p
        for p in meta["packages"]
        if Path(p["manifest_path"]).resolve() == ROOT / "Cargo.toml"
    ]
    return rust.partition(package["targets"])


def collect(prefix, pyroot, revision, solver, expected):
    commit = subprocess.check_output(
        ["git", "rev-parse", "--verify", revision + "^{commit}"], text=True, cwd=ROOT
    ).strip()
    subprocess.run(
        [
            "git",
            "diff",
            "--quiet",
            commit,
            "--",
            "Cargo.toml",
            "Cargo.lock",
            "rust-toolchain.toml",
            "src",
            "examples",
            "tests",
            "tools",
        ],
        cwd=ROOT,
        check=True,
    )
    require(sha(solver) == expected.lower(), "release binary mismatch")
    rc = rust_groups()
    groups = {g: checked(Path(str(prefix) + g), g, check_rust, rc) for g in rust.GROUPS}
    _, pc = python.discover(ROOT)
    groups.update({g: checked(pyroot / g, g, check_python, pc) for g in python.GROUPS})
    require(sha(solver) == expected.lower(), "release changed during inspection")
    return {
        "source_revision": commit,
        "release_sha256": expected.lower(),
        "groups": groups,
        "integration_targets": sum(map(len, rc.values())),
        "passed": {
            language: sum(
                v["passed"] for k, v in groups.items() if k.startswith(language + "-")
            )
            for language in ("rust", "python")
        },
    }


if __name__ == "__main__":
    require(__debug__, "enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("rust_prefix", type=Path)
    cli.add_argument("python_root", type=Path)
    cli.add_argument("revision")
    cli.add_argument("solver", type=Path)
    cli.add_argument("expected_hash")
    cli.add_argument("output", type=Path)
    a = cli.parse_args()
    result = collect(
        a.rust_prefix, a.python_root, a.revision, a.solver, a.expected_hash
    )
    with a.output.open("x", encoding="utf-8", newline="\n") as f:
        print(json.dumps(result, indent=2, allow_nan=False), file=f)
    print(result["passed"])
