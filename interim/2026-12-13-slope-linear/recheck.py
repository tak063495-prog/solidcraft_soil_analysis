"""Try a verified Newton proposal after increasing the material partition."""

import argparse
import hashlib
import shutil
import subprocess
from pathlib import Path

from compare import load, require
from experiment import HERE, ROOT, frozen, replay, sources
from retain import BINARY, DIGEST, REFERENCE, RUN, entry, execute
from retain_current import VERSION
from spacing import JOB

# Generation, accepted steps to try, number rejected before the checkpoint,
# start, starting width, matched load, checkpoint checksum, run checksum.
CASES = {
    "late": (
        18,
        1,
        3,
        0.96875,
        1 / 256,
        0.97265625,
        "8d83d805c103c9785470fc88d7e66e3fb3f51640033ed6a6a6f9ae882575bfd0",
        "3b1ae6c21371a72cc05d836632435b12b2b21864de7d8567fb685318b1b65281",
    ),
    "span": (
        15,
        8,
        3,
        0.875,
        1 / 256,
        0.90625,
        "f8b15d8f9e80ed36c5ac6d1653467202e4cb36aa319adbe180eb81549c86e719",
        "91916e03c02318259d29ee5e8defc09af017f50fe04d534fa1ad09895d33363d",
    ),
    "onset": (
        2,
        8,
        1,
        0.46875,
        1 / 64,
        0.5,
        "06b91068d641dd6521199483ab1d1ea3eb2b6e36a5768258856254e13331ab1e",
        "7984be1b8073b03c5b2f4544f2a78aaa356daa17e3aa87e26be903486c52a021",
    ),
}
ENDPOINTS = {
    "span": "6416bed6052f79bb82d5bda3f5ab693a163cb7cef39511a1bcc6bc4bcba3fdd4",
    "onset": "cb8a31cd753066e818a98be433b2da44e19cb5b21454358d51e5bfe2c23353ec",
}


def driver():
    text = entry(19).decode()
    arms = []
    for mode, (gen, n, bad, start, width, _, digest, run) in CASES.items():
        arms.append(
            f'"{mode}" => ({gen * 8 + bad}usize, {bad}usize, {start}, {width}, {n}usize, "{digest}", "{run}"),'
        )
    choice = (
        "let (attempts_before, rejects_before, start, width, limit, hash, saved_hash) = match mode {\n"
        + "\n".join(arms)
        + '\n_=>panic!("unexpected mode") };'
    )
    for old, new in (
        ('assert_eq!(mode, "retain");', choice),
        (
            'directory.join("origin.json")',
            'directory.join(format!("{mode}-origin.json"))',
        ),
        ('"' + DIGEST + '"', "hash"),
        ('"' + RUN + '"', "saved_hash"),
        (
            "let old = run.geostatic.unwrap();",
            "assert!(settings.geostatic_retain_iterate);\n    let old = run.geostatic.unwrap();",
        ),
        ("count, 156", "count, attempts_before"),
        ("!a.accepted).count(), 4", "!a.accepted).count(), rejects_before"),
        ("0.947265625", "start"),
        ("1. / 512.", "width"),
        ("Some(old), Some(8)", "Some(old), Some(limit)"),
        (
            'directory.join("candidate-fields.json")',
            'directory.join(format!("{mode}-fields.json"))',
        ),
    ):
        require(text.count(old) == 1, "unknown driver")
        text = text.replace(old, new)
    return text.encode()


def solver():
    raw = subprocess.check_output(
        ["git", "cat-file", "blob", VERSION + ":src/stages.rs"], cwd=ROOT
    )
    raw = raw.replace(b"\r\n", b"\n")
    anchor = b"                    partition_restart = Some(if retain {"
    require(raw.count(anchor) == 1, "unknown repartition")
    raw = raw.replace(
        anchor, (HERE / "recheck.rs.inc").read_bytes().rstrip() + b"\n" + anchor
    )
    site = b"    while report.progress < 1. - 1e-12 {"
    require(raw.count(site) == 1, "unknown geostatic loop")
    raw = raw.replace(
        site,
        b"""    let stop_load = match report.progress {
        0.96875 => 0.97265625,
        0.875 => 0.90625,
        0.46875 => 0.5,
        _ => panic!("unexpected initial load"),
    };
    while report.progress < 1. - 1e-12 {
        if report.progress >= stop_load {
            assert_eq!(report.progress, stop_load);
            report.failure_reason = Some("checkpoint_requested".into());
            break;
        }""",
    )
    return raw + b"\npub mod trial;\n"


def check(work):
    files = sources(work)
    require(
        replay.sha(work / "mesh.json") == REFERENCE["files_sha256"]["mesh.json"]
        and files["src/stages.rs"] == hashlib.sha256(solver()).hexdigest()
        and (work / "src/stages/trial.rs").read_bytes() == driver()
        and all(
            replay.sha(work / (mode + "-origin.json")) == spec[-2]
            for mode, spec in CASES.items()
        ),
        "changed diagnostic",
    )
    return {
        "files": files,
        "revision": VERSION,
        "binary": replay.sha(work / BINARY),
        "inputs": {m: s[-2] for m, s in CASES.items()},
    }


def run(work, mesh, archive):
    root = (ROOT / "runs").resolve()
    require(
        work.is_relative_to(root)
        and work != root
        and not work.exists()
        and not work.is_relative_to(archive),
        "use a fresh directory in runs",
    )
    require(
        replay.sha(mesh) == REFERENCE["files_sha256"]["mesh.json"], "incorrect mesh"
    )
    inputs = {}
    for mode, case in CASES.items():
        gen = case[0]
        path = archive / f"generation-{gen}"
        rec = load(path / "recovery.json")
        origin = path / f"recovery-checkpoint-{gen % 2}.json"
        require(
            rec["job_id"] == JOB
            and rec["generation"] == gen
            and rec["checkpoint"] == origin.name
            and rec["checkpoint_sha256"] == case[-2] == replay.sha(origin)
            and rec["run_sha256"] == case[-1],
            "different origin",
        )
        inputs[mode] = origin
    main = driver()
    code = solver()
    frozen(work, VERSION)
    (work / "src/stages/trial.rs").write_bytes(main)
    (work / "src/stages.rs").write_bytes(code)
    shutil.copyfile(mesh, work / "mesh.json")
    for mode, origin in inputs.items():
        shutil.copyfile(origin, work / (mode + "-origin.json"))
    execute(work, check, tuple(CASES))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("work", "mesh", "archive"):
        cli.add_argument(key, type=Path)
    a = cli.parse_args()
    run(a.work.resolve(), a.mesh.resolve(), a.archive.resolve())
