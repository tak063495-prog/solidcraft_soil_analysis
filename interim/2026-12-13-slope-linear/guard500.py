"""Replay the first rejected R500 increment with reversible repartition trials."""

import argparse
import shutil
import subprocess
from pathlib import Path

from compare import load, require
from experiment import PREVIOUS, ROOT, frozen, replay, sources
from retain import BINARY, DIGEST, RUN, entry, execute

REV = "7aabd9c6603017e21c3cb6431af8871cea329ffe"
REF = load(PREVIOUS / "recheck-r500-input.json")
ORIGIN = "67f95fbd159fff17fd6a9b5dca6fe9c3deb627db0151a6eb969d02d218e418f7"
SAVED = "884c42912037351255929c95b747a7be6a4b6292f50d14312f603484454255b7"


def replace(text, pairs):
    for old, new in pairs:
        require(text.count(old) == 1, f"unknown probe site: {old!r}")
        text = text.replace(old, new)
    return text.encode()


def driver():
    return replace(
        entry(19).decode(),
        [
            ('mode, "retain"', 'mode, "guard"'),
            (DIGEST, ORIGIN),
            (RUN, SAVED),
            ("count, 156", "count, 8"),
            ("!a.accepted).count(), 4", "!a.accepted).count(), 0"),
            ("0.947265625", "0.25"),
            ("1. / 512.", "1. / 32."),
            (
                "let old = run.geostatic.unwrap();",
                """assert!(settings.geostatic_recheck_step && settings.geostatic_retain_iterate);
    let old = run.geostatic.unwrap();""",
            ),
        ],
    )


def solver():
    original = (
        subprocess.check_output(
            ["git", "cat-file", "blob", REV + ":src/stages.rs"], cwd=ROOT
        )
        .decode()
        .replace("\r\n", "\n")
    )
    loop = "    while report.progress < 1. - 1e-12 {"
    start = "            let mut trust_rejections = 0;"
    take = """                            if take {
                                u = candidate;
                                partition_restart = Some("material_repartition_step");
                                break;
                            }"""
    return (
        replace(
            original,
            [
                (
                    loop,
                    loop
                    + """
        if report.progress >= 0.46875 {
            assert_eq!(report.progress, 0.46875);
            report.failure_reason = Some("checkpoint_requested".into());
            break;
        }""",
                ),
                (
                    start,
                    start
                    + """
            let prior = (stage == 0 && progress == 0.46875).then(|| partitions.clone());""",
                ),
                (
                    take,
                    """                            if prior.is_some() {
                                println!("{}", serde_json::json!({
                                    "kind": "guard", "iteration": iteration, "alpha": alpha,
                                    "before": relative, "refreshed": refreshed / scale,
                                    "trial": trial.map(|r| r / scale), "take": take,
                                    "peak": partitions.iter().max()
                                }));
                            }
"""
                    + take
                    + """
                            if let Some(saved) = &prior {
                                partitions.clone_from(saved);
                                repartition = false;
                                alpha *= 0.5;
                                continue;
                            }""",
                ),
            ],
        )
        + b"\npub mod trial;\n"
    )


def check(work):
    require(
        replay.sha(work / "mesh.json") == REF["files_sha256"]["mesh.json"]
        and replay.sha(work / "origin.json") == ORIGIN
        and (work / "src/stages.rs").read_bytes() == solver()
        and (work / "src/stages/trial.rs").read_bytes() == driver(),
        "changed replay input or algorithm",
    )
    return {
        "revision": REV,
        "files": sources(work),
        "binary": replay.sha(work / BINARY),
        "checkpoint": ORIGIN,
    }


def run(work, mesh, archive):
    root = (ROOT / "runs").resolve()
    require(
        work.is_relative_to(root)
        and work != root
        and not work.exists()
        and not work.is_relative_to(archive),
        "use a fresh runs directory",
    )
    folder = archive / "generation-1"
    origin = folder / "recovery-checkpoint-1.json"
    rec = load(folder / "recovery.json")
    require(
        rec["generation"] == 1
        and rec["job_id"] == REF["job_id"]
        and rec["checkpoint"] == origin.name
        and rec["checkpoint_sha256"] == ORIGIN == replay.sha(origin)
        and rec["run_sha256"] == SAVED
        and replay.sha(mesh) == REF["files_sha256"]["mesh.json"],
        "incorrect replay origin",
    )
    main, code = driver(), solver()
    frozen(work, REV)
    (work / "src/stages/trial.rs").write_bytes(main)
    (work / "src/stages.rs").write_bytes(code)
    shutil.copyfile(mesh, work / "mesh.json")
    shutil.copyfile(origin, work / "origin.json")
    execute(work, check, ("guard",))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("work", "mesh", "archive"):
        cli.add_argument(key, type=Path)
    a = cli.parse_args()
    run(a.work.resolve(), a.mesh.resolve(), a.archive.resolve())
