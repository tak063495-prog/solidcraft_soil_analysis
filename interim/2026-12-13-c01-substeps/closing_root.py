"""Build an isolated reclosure proposal trial from the unchanged C-01 controls."""

import argparse
import os
import shutil
import subprocess
from pathlib import Path

from closure import MASK, PATH, replace
from endpoint_impact import inventory
from uniform import DRIVER, ROOT, binary, read, require, save, sha

EVENT = "src/joints_friction_event.rs"
CONTROL = "src/joints_global_step.rs"

PREDICTOR = """
/// Candidate only. On either side of reclosure the gap can have a different
/// slope. Extrapolate two points from one side if the zero is bracketed by
/// the other half and the gap is closing. Never use this to set a state.
pub(super) fn closing_fraction(gaps: [f64; 3], half: usize) -> Option<f64> {
    let [a, b, c] = gaps;
    let root = match half {
        0 if a > 0. && b <= 0. && c < b => 1. - b / (c - b),
        1 if a > b && b > 0. && c <= 0. => -b / (b - a),
        _ => return None,
    };
    (root > 0. && root < 1.).then_some(root)
}

#[cfg(test)]
mod closure_proposal {
    use super::closing_fraction as predict;

    #[test]
    fn locates_a_kink_from_either_side() {
        assert_eq!(predict([2.25,-0.25,-1.25], 0),Some(0.75));
        assert_eq!(predict([3.75,0.75,-0.75], 1),Some(0.25));
    }

    #[test]
    fn leaves_opening_zeroes_recrossing_and_extrapolation_outside_to_fallback() {
        for g in [[-1.,1.,2.],[1.,0.,-1.],[1.,-1.,1.],[1.,-1.,-1.],[1.,-1.,-1.5]] {
            assert_eq!(predict(g,0),None);
        }
        for g in [[1.,1.,-1.],[0.5,1.,-1.],[1.,0.75,-1.],[-1.,1.,-1.],[1.,0.,-1.]] {
            assert_eq!(predict(g,1),None);
        }
    }
}
"""

BRANCH = """                        if gaps[half] > 0. && gaps[half + 1] <= 0. {
                            guard = minimum;
                        }
                        friction_event::closing_fraction(gaps, half)
                            .or_else(|| friction_event::opening_fraction(gaps, half))"""

CROSSINGS = """            closing_intervals: (0..a.points.len()).filter_map(|i| {
                let gaps = [a, b, d].map(|state| {
                    let point = &state.points[i];
                    point.elastic_jump().dot(&nalgebra::Vector3::from(point.normal))
                });
                gaps.windows(2).any(|g| g[0] > 0. && g[1] <= 0.).then_some((i, gaps))
            }).collect(),"""


def edits(name, code):
    if name == EVENT:
        return code.rstrip() + "\n" + PREDICTOR
    if name == CONTROL:
        return replace(
            code,
            "                        friction_event::opening_fraction(gaps, half)",
            BRANCH,
        )
    if name == PATH:
        code = replace(
            code,
            "pub struct PathErrorAudit {",
            "pub struct PathErrorAudit {\n    pub closing_intervals: Vec<(usize, [f64; 3])>,",
        )
        k = "        let mut audit = PathErrorAudit {"
        return replace(code, k, k + "\n" + CROSSINGS)
    require(name == DRIVER, "unexpected file")
    key = "            let path = a.joint_path_error.as_ref().map(|e| json!({"
    code = replace(code, key, MASK + key)
    key = '"midpoint":e.midpoint_progress,"rejected":e.reject'
    return replace(
        code,
        key,
        key
        + """, "closing":e.closing_intervals, "next":e.proposed_increment,
                    "masks":[open_mask(&e.old_status),open_mask(&e.midpoint_status),open_mask(&e.fine_status)]""",
    )


def prepare(base, work):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not os.environ.get("CARGO_TARGET_DIR"),
        "private build only",
    )
    meta = read(base / "build.json")
    require(
        meta == read(base / "refined.json")["build"]
        and sha(binary(base)) == meta["driver_sha256"],
        "wrong baseline",
    )
    require(
        all(sha(base / file) == v for file, v in meta["compiled"].items()),
        "modified source",
    )
    work.mkdir(parents=True)
    for name in ("Cargo.toml", "Cargo.lock", "rust-toolchain.toml"):
        shutil.copyfile(base / name, work / name)
    for folder in ("src", "examples"):
        shutil.copytree(base / folder, work / folder)
    apply_and_build(base, work, meta)
    meta.update(
        driver_sha256=sha(binary(work)),
        refined_sha256=sha(base / "refined.json"),
        proposal="same_side_closing",
    )
    save(work / "build.json", meta)


def apply_and_build(base, work, meta):
    for name in (EVENT, CONTROL, PATH, DRIVER):
        source = base / name
        (work / name).write_text(
            edits(name, source.read_text(encoding="utf8")),
            encoding="utf8",
            newline="\n",
        )
        meta["compiled"][name] = sha(work / name)
    before, after = inventory(base), inventory(work)
    require(
        before.keys() == after.keys()
        and {k for k in before if before[k] != after[k]}
        == {EVENT, CONTROL, PATH, DRIVER},
        "other changes",
    )
    # Unit tests elsewhere in the crate embed these fixtures with include_str!.
    for fixture in (ROOT / "examples").glob("*.json"):
        shutil.copyfile(fixture, work / "examples" / fixture.name)
    for mode, options in [
        ("build", ["--example", "c01_methods"]),
        ("test", ["--lib", "closure_proposal"]),
    ]:
        subprocess.run(
            ["cargo", mode, "--release", "--locked", "--offline", *options],
            cwd=work,
            check=True,
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("base", type=Path)
    cli.add_argument("work", type=Path)
    args = cli.parse_args()
    prepare(args.base.resolve(), args.work.resolve())
