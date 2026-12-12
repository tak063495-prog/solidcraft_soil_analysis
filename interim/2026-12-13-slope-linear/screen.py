"""Vary ILUT drop and fill on the same archived Griffiths trial."""

import argparse
import hashlib
from pathlib import Path

from compare import load, require
from experiment import (
    HERE,
    INJECTION,
    OPTION,
    REFERENCE,
    assemble,
    replay,
    run_trials,
    sources,
)

TRIAL = "src/stages/trial.rs"
PLAN = {
    "ilu0": None,
    "drop3_64": {"drop_tolerance": 1e-3, "fill_limit": 64},
    "drop4_64": {"drop_tolerance": 1e-4, "fill_limit": 64},
    "drop3_200": {"drop_tolerance": 1e-3, "fill_limit": 200},
    "ilut": OPTION,
}


def injection():
    cases = []
    for key, opts in PLAN.items():
        name = {"ilu0": "no", "ilut": "yes"}.get(key, key)
        option = (
            "None"
            if opts is None
            else (
                "Some(crate::linalg::IlutOptions { drop_tolerance: "
                + str(opts["drop_tolerance"])
                + ", fill_limit: "
                + str(opts["fill_limit"])
                + " })"
            )
        )
        cases.append(f'            "{name}" => {option},')
    return (
        """
    {
        assert_eq!(mode, "h9");
        let crate::linalg::LinearSolver::SparseGmresIlu0 { options } =
            &mut case.settings.linear_solver else { panic!("expected GMRES") };
        assert!(options.ilut.is_none());
        options.ilut = match std::env::var("SC_TEST_ILUT").unwrap().as_str() {
"""
        + "\n".join(cases)
        + """
            _ => panic!("invalid screening case"),
        };
    }
"""
    )


def expected_sources():
    manifest = load(HERE / "evidence/new-build.json")["files"]
    original = (replay.HERE / "trial.rs").read_text(encoding="utf8")
    marker = "    case.validate()?;"
    require(original.count(marker) == 1, "unexpected trial")

    def digest(block):
        return hashlib.sha256(
            original.replace(marker, block + marker).encode()
        ).hexdigest()

    require(manifest[TRIAL] == digest(INJECTION), "different experiment")
    manifest[TRIAL] = digest(injection())
    return manifest


def prepare(directory):
    assemble(directory)
    trial = directory / TRIAL
    data = trial.read_text(encoding="utf8")
    require(data.count(INJECTION) == 1, "different option hook")
    trial.write_text(
        data.replace(INJECTION, injection()), encoding="utf8", newline="\n"
    )
    require(sources(directory) == expected_sources(), "build inputs differ")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("directory", type=Path)
    args = cli.parse_args()
    folder, directory = args.folder.resolve(), args.directory.resolve()
    replay.inputs(folder, REFERENCE)
    prepare(directory)
    run_trials(folder, directory, list(PLAN))
