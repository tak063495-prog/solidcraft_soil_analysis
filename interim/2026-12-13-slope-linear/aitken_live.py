"""Enable the shipping Aitken option on exactly the held-out h7 increment."""

import argparse
import json
import os
import subprocess
from pathlib import Path

import aitken
from aitken_audit import EVIDENCE, sift, summary
from compare import check, events, load, require
from experiment import HERE, REFERENCE, ROOT, frozen, replay, sources
from growth import binary
from parent_probe import TRIAL

REVISION = "0071e5652b3f739f396ddd947fb0fd755933d91c"
LIVE = HERE / "aitken-production"
PINS = {
    "src/plane_strain_2d.rs": "dacabd94da8eb503ff46a9c3153c1e88f608069d7ac3cf94d0b9a3448991d3e6",
    "src/spatial_convergence.rs": "97b55e0f9e216b8bdb446a5a9dc0ea5abf7604ddba71166973375eac6e60c59c",
    "src/stages/aitken.rs": "b602cf7f50ca30147c384437af1143234f027c96c81fcb5cf7d899a1e49c3033",
    "src/stages/trial.rs": "522526479cf9f69f32ec907d8d83e382f5cbd55c65e8765cd3676da73cce1e19",
    "src/stages.rs": "e37738a6b9b344e8db4c24ddf9b6e4d398e1ed159f73749f0387d9702ecef8eb",
}


def manifest():
    return aitken.manifest() | PINS


def assemble(work):
    frozen(work, REVISION)
    code = aitken.trial()
    mark = b"    case.validate()?;"
    require(code.count(mark) == 1, "changed trial")
    (work / TRIAL).write_bytes(
        code.replace(mark, b"    case.settings.geostatic_aitken = true;\n" + mark)
    )
    require(sources(work) == manifest(), "unexpected solver or trial")


def execute(work, source):
    replay.inputs(source, REFERENCE)
    assemble(work)
    subprocess.run(
        ["cargo", "build", "--offline", "--locked", "--release", "--example", "replay"],
        cwd=work,
        check=True,
    )
    exe = binary(work)
    build = {
        "revision": REVISION,
        "binary": replay.sha(exe),
        "files": sources(work),
        "pins": aitken.PINS,
    }
    require(build["files"] == manifest(), "changed sources")
    (work / "build.json").write_text(
        json.dumps(build, indent=2) + "\n", encoding="utf8", newline="\n"
    )
    require(not (work / "stop").exists(), "stopped before solve")
    print("begin h7", flush=True)
    with (work / "h7.jsonl").open("xb") as output:
        subprocess.run([exe, source, "h7"], check=True, stdout=output)
    replay.inputs(source, REFERENCE)
    require(
        replay.sha(exe) == build["binary"] and sources(work) == manifest(),
        "changed binary or sources",
    )
    print("end h7", flush=True)


def verify(directory):
    build = load(directory / "build.json")
    require(
        build["files"] == manifest()
        and build["revision"] == REVISION
        and build["pins"] == aitken.PINS,
        "unexpected sources",
    )
    require(
        summary(EVIDENCE) == load(EVIDENCE / "summary.json"), "changed isolated run"
    )
    control, _ = sift(events(EVIDENCE / "h7.jsonl"))
    control[0]["settings"]["geostatic_aitken"] = True
    expected = check(control, "ilu0", control[0]["binary"], baseline=control)
    observed = check(
        events(directory / "h7.jsonl"), "ilu0", build["binary"], baseline=control
    )
    require(
        observed["accepted"]
        and observed["trace_without_binary_and_timings"]
        == expected["trace_without_binary_and_timings"],
        "the integrated option did not reproduce the isolated trace",
    )
    return {
        "build_sha256": replay.sha(directory / "build.json"),
        "trace_sha256": replay.sha(directory / "h7.jsonl"),
        "reference_sha256": replay.sha(EVIDENCE / "h7.jsonl"),
        "trial": observed,
    }


def retain(work, out):
    result = verify(work)
    out.mkdir(parents=True)
    for name in ("build.json", "h7.jsonl"):
        (out / name).write_bytes((work / name).read_bytes())
    require(verify(out) == result, "copy changed")
    (out / "summary.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("source", type=Path)
    cli.add_argument("--retain", type=Path)
    args = cli.parse_args()
    runs = (ROOT / "runs").resolve()
    work = args.work.resolve()
    require(
        work.is_relative_to(runs)
        and work != runs
        and not os.environ.get("CARGO_TARGET_DIR"),
        "private build required",
    )
    execute(work, args.source.resolve())
    print(verify(work))
    if args.retain:
        retain(work, args.retain)
