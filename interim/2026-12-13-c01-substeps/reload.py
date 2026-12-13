"""Double only the local contact substep floor during C-01 reload."""

import argparse
from pathlib import Path

from reference_volume import SOURCE, inputs, reference
from uniform import HERE, LEVELS, path_case, read, require, save
from volume_update import build, solve, verify

ANCHOR = b"                    *count = (*count).max(minimum);"
CHANGE = b"""                    // Diagnostic: refine the local path on reload only.
                    let floor = if stage == 5 {
                        assert_eq!(self.case.stages[stage - 1].name(), "reload");
                        assert!(matches!(minimum, 8 | 16 | 32));
                        2 * minimum
                    } else {
                        minimum
                    };
                    *count = (*count).max(floor);"""


def refine(raw):
    require(
        raw.count(ANCHOR) == 1 and b"refine the local path" not in raw,
        "unexpected local update",
    )
    patch = CHANGE.replace(b"\n", b"\r\n") if b"\r\n" in raw else CHANGE
    return raw.replace(ANCHOR, patch)


def reload_only(raw):
    return refine(reference(raw))


def verify_reload(base, work):
    data = verify(base, work, source_file=SOURCE, update=reload_only)
    previous = read(HERE / "reference-volume.json")
    require(
        data["compiled"]["src/mc.rs"] == previous["material_sha256"],
        "different bulk material",
    )
    return data


def check_case():
    inputs()
    for n in LEVELS:
        trial = path_case("original", n, refine_local=True)
        require(
            trial["stages"][4]["name"] == "reload"
            and trial["joint_system"]["global_step_control"]["path_error"][
                "minimum_contact_substeps"
            ]
            == n // 32,
            "unexpected stage or floor",
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=Path)
    cli.add_argument("work", type=Path)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--level", type=int, choices=LEVELS)
    mode.add_argument("--audit", type=Path)
    cli.add_argument(
        "--reference", type=Path, help="seed volume control for comparison"
    )
    a = cli.parse_args()
    base, work = a.base.resolve(), a.work.resolve()
    check_case()
    if a.audit:
        from reload_audit import audit

        path = (
            a.reference.resolve()
            if a.reference
            else work.with_name("c01-reference-volume")
        )
        save(a.audit, audit(base, work, path))
    elif a.level:
        solve(base, work, a.level, validate=verify_reload)
    else:
        build(base, work, source_file=SOURCE, update=reload_only)
        verify_reload(base, work)
