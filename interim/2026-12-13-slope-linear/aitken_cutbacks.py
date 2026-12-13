"""Replay the first and second Aitken cutbacks from the same committed parent."""

import argparse
from pathlib import Path

from aitken_stop import TRIAL, prepare, run, sources
from aitken_stop import assemble as original
from compare import require

MODES = ("d1024", "d2048")


def replace(text, source, replacement):
    require(text.count(source) == 1, "changed trial or solver")
    return text.replace(source, replacement)


def assemble(folder):
    original(folder)
    # Stop after a rejection too. Do not allow equilibrate to try the next
    # smaller step (the production limit only counts accepted increments).
    path = folder / "src/stages.rs"
    stop = "if report.next_increment < settings.minimum_increment {"
    solver = replace(
        path.read_text(encoding="utf8"),
        stop
        + '\n                    report.failure_reason = Some(format!("geostatic cutback exhausted: {reason}"));',
        "if limit == Some(1) {\n                    report.failure_reason = Some(reason);\n                    break;\n                }\n                "
        + stop
        + '\n                    report.failure_reason = Some(format!("geostatic cutback exhausted: {reason}"));',
    )
    path.write_text(solver, encoding="utf8", newline="\n")
    # Keep the original probe's inputs, parent checks and serialization.
    path = folder / TRIAL
    code = path.read_text(encoding="utf8")
    code = replace(code, "the exhausted 1/4096 trial", "the selected cutback")
    code = replace(
        code,
        'assert_eq!(mode, "n60");',
        """let (keep, divisor, force) = match mode {
        "d1024" => (295, 1024., "1.2245354338910722e-8"),
        "d2048" => (296, 2048., "1.5855303599227333e-8"),
        _ => panic!("unexpected cutback"),
    };""",
    )
    code = replace(
        code,
        "let failed = saved.attempts.pop().unwrap();",
        """for a in &saved.attempts[keep..] {
        assert!(!a.accepted && a.committed_state_unchanged_on_rejection);
        assert_eq!(a.progress_from, saved.progress);
    }
    saved.attempts.truncate(keep + 1);
    let failed = saved.attempts.pop().unwrap();""",
    )
    code = replace(code, "2985. / 4096.", "saved.progress + 1. / divisor")
    code = replace(
        code,
        '"numerical solve failed: Newton iteration limit; material force residual=3.3796258007767924e-8"',
        'format!("numerical solve failed: Newton iteration limit; material force residual={force}")',
    )
    code = replace(
        code, "report.attempts.len(), 298", "report.attempts.len(), keep + 1"
    )
    code = replace(code, "report.attempts[..297]", "report.attempts[..keep]")
    code = replace(
        code,
        '"mode":mode,"settings":case.settings',
        '"mode":mode,"kept":keep,"settings":case.settings',
    )
    path.write_text(code, encoding="utf8", newline="\n")
    return sources(folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("action", choices=("prepare", *MODES))
    args = parser.parse_args()
    work, job = args.work.resolve(), args.job.resolve()
    if args.action == "prepare":
        prepare(work, job, assembler=assemble)
    else:
        run(work, job, assembler=assemble, mode=args.action)
