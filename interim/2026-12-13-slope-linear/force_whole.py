"""Enable a zero-Newton predictor test at exactly the original next gravity target."""

import argparse
from pathlib import Path

import force_follow
import force_native
import partition_limit
from column_probe import inject

MODE = "force_whole"


def code():
    files = force_follow.code()
    for name, needle, value in (
        (
            "src/stages.rs",
            "if stage == 0 && progress == 4069. / 4096. {",
            """static PROBE_ENTERED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
    if stage == 0 && progress == 4069. / 4096.
        && !PROBE_ENTERED.swap(true, std::sync::atomic::Ordering::SeqCst) {""",
        ),
        ("src/stages/trial.rs", force_follow.MODE, MODE),
        (
            "src/stages.rs",
            "assert!(g > 4068. / 4096. && g < progress);",
            "assert_eq!(g, progress);",
        ),
    ):
        files[name] = inject(files[name].decode(), needle, value).encode()
    return files


def check(folder):
    return partition_limit.check(folder, code)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("work", type=Path)
    args = cli.parse_args()
    force_native.build(
        args.job.resolve(), args.work.resolve(), source=code, verify=check
    )
