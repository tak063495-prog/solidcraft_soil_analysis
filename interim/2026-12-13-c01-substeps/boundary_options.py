"""Exercise opt-in boundary integration controls on the held-out 80% opening."""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path

from closing_root import DRIVER, PATH, edits
from endpoint_impact import inventory
from transfer import transfer_case
from uniform import (
    CAP,
    GROUND,
    LEVELS,
    MESH,
    binary,
    copy_inputs,
    path_case,
    read,
    require,
    run_case,
    save,
    sha,
)

CANDIDATE = "1f1493c9bc6603fe01c426e5a0d21d30a930d6579ea0782fa0b9306bf274e7cd"


def digest(source):
    return hashlib.sha256(
        json.dumps(inventory(source), sort_keys=True).encode()
    ).hexdigest()


def options(n, *, reduced):
    case = transfer_case(n) if reduced else path_case("original", n, refine_local=True)
    settings = case["settings"]
    path = case["joint_system"]["global_step_control"]["path_error"]
    require(
        [s["name"] for s in case["stages"]]
        == ["shear", "open", "recontact", "reverse", "reload", "return"]
        and path["minimum_contact_substeps"] == n // 32
        and settings["minimum_increment"] == 1 / (65536 * n)
        and path["resolve_slip_path"] is True,
        "unexpected base path",
    )
    path["one_sided_reclosure"] = True
    settings["mc_seed_void_ratio"] = True
    refinements = {"reload": {"minimum_contact_substeps": n // 16}}
    if reduced:
        refinements["open"] = {"minimum_increment": settings["minimum_increment"] / 4}
    settings["boundary_refinements"] = refinements
    return case


def prepare(source, work):
    require(digest(source) == CANDIDATE, "unidentified options build")
    copy_inputs(work, source)
    # Same trial cap, mask, gaps, state fields and audit log as the isolated control.
    for name in (DRIVER, PATH):
        f = work / name
        f.write_text(
            edits(name, f.read_text(encoding="utf8")), encoding="utf8", newline="\n"
        )
    inputs = inventory(work)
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
    require(
        inventory(work) == inputs and digest(source) == CANDIDATE, "changed sources"
    )
    save(
        work / "build.json",
        {
            "source": CANDIDATE,
            "compiled": inputs,
            "cap": CAP,
            "driver_sha256": sha(binary(work)),
            "mesh_sha256": sha(MESH),
            "ground_sha256": sha(GROUND),
        },
    )


def verify(work):
    build = read(work / "build.json")
    require(
        build["source"] == CANDIDATE
        and build["cap"] == CAP
        and build["compiled"] == inventory(work)
        and build["driver_sha256"] == sha(binary(work))
        and build["mesh_sha256"] == sha(MESH)
        and build["ground_sha256"] == sha(GROUND),
        "driver or inputs changed",
    )
    return build


def folder(work, n, reduced):
    return work / (f"reduced-{n}" if reduced else "control-256")


def execute(work, n, reduced):
    require(reduced or n == 256, "one equivalence check only")
    verify(work)
    dest = folder(work, n, reduced)
    run_case(work, dest, options(n, reduced=reduced))
    verify(work)
    print(dest.name, read(dest / "result.json")["complete"], flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--build", type=Path)
    group.add_argument("--control", action="store_true")
    group.add_argument("--level", type=int, choices=LEVELS)
    a = cli.parse_args()
    work = a.work.resolve()
    if a.build:
        prepare(a.build.resolve(), work)
    else:
        execute(work, a.level or 256, not a.control)
