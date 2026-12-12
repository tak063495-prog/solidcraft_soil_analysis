"""Set up the pretrial experiment on a private, untracked solver copy.

A forecast may halve the next proposal before the first equilibrium.
It cannot accept a state, update a parent or override any of the original
residual, friction, step doubling or attempt budget checks.
"""

import argparse
import os
import shutil
import subprocess
from pathlib import Path

from paths import HERE, ROOT, ROUTES, require, sha, solve, write

SOURCE = "joint_pretrial_observer.rs"
HOOK = """    fn preflight_half(&self, _p: &Progress) -> Result<bool> {
        Ok(false)
    }
"""
CHECK = """            // A preliminary proposal is charged against the same attempt
            // cap even if no equilibrium was attempted. The parent stays fixed.
            if stage_index + 1 == 2 && stage.name() == "probe"
                && global_control.is_some()
                && let Some(observer) = model.observer
                && observer.preflight_half(&model.progress(
                    crate::stage_control::Kind::AttemptStarted,
                    stage_index + 1,
                    next,
                ))?
            {
                increment = (next - progress) * 0.5;
                if increment < case.settings.minimum_increment {
                    return Err(Error::Input("forecast exceeded minimum step".into()));
                }
                continue;
            }
"""
DECISION = """        // No predicted event is used as a landing point. In case of
        // opening, an unresolved direction or an event, solve as usual.
        let shorten = h * 0.5 >= self.minimum && forecast.as_ref().is_some_and(|f| {
            f.friction_event.is_none()
                && (f.slip_errors_m.iter().flatten().any(|e| e.abs() > f.slip_budget_m)
                    || f.dissipation_errors_kpa_m.iter().any(|e| e.abs() > f.dissipation_budget_kpa_m))
        });
"""


def replace_once(text, key, replacement):
    require(text.count(key) == 1, "source changed: " + key)
    return text.replace(key, replacement)


def prepare(work, halve):
    require(work.is_relative_to((ROOT / "runs").resolve()), "use new runs/ directory")
    work.mkdir(parents=True, exist_ok=False)
    for name in ("Cargo.toml", "Cargo.lock", "rust-toolchain.toml"):
        shutil.copyfile(ROOT / name, work / name)
    shutil.copytree(ROOT / "src", work / "src")
    (work / "examples").mkdir()
    code = (HERE / SOURCE).read_text(encoding="utf8")
    if halve:
        trait = work / "src/stage_control.rs"
        key = "    fn on_progress(&self, progress: &Progress) -> Result<()>;"
        trait.write_text(
            replace_once(trait.read_text(), key, key + "\n" + HOOK), newline="\n"
        )
        stages = work / "src/stages.rs"
        key = "            let target: Vec<_> = if matches!(stage, Stage::ResetDisplay { .. }) {"
        stages.write_text(
            replace_once(stages.read_text(encoding="utf8"), key, CHECK + key),
            encoding="utf8",
            newline="\n",
        )
        code = replace_once(
            code,
            "fn on_progress(&self, p: &Progress) -> Result<()> {",
            "fn on_progress(&self, _: &Progress) -> Result<()> { Ok(()) }\n    fn preflight_half(&self, p: &Progress) -> Result<bool> {",
        )
        code = replace_once(code, "return Ok(());", "return Ok(false);")
        key = "        let mut stream = self.stream.borrow_mut();"
        code = replace_once(code, key, DECISION + key)
        code = replace_once(
            code, '"forecast":forecast,', '"shorten":shorten,"forecast":forecast,'
        )
        code = replace_once(
            code,
            "stream.flush()?;\n        Ok(())",
            "stream.flush()?;\n        Ok(shorten)",
        )
    (work / "examples" / SOURCE).write_text(code, encoding="utf8", newline="\n")
    inputs = [
        "Cargo.toml",
        "Cargo.lock",
        "rust-toolchain.toml",
        "src/stages.rs",
        "src/stage_control.rs",
        "examples/" + SOURCE,
    ]
    write(
        work / "experiment.json",
        {"shorten": halve, "sources": {p: sha(work / p) for p in inputs}},
    )


def build(work):
    require(not os.environ.get("CARGO_TARGET_DIR"), "isolated build required")
    subprocess.run(
        [
            "cargo",
            "build",
            "--locked",
            "--offline",
            "--release",
            "--example",
            Path(SOURCE).stem,
        ],
        cwd=work,
        check=True,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("workspace", type=Path)
    cli.add_argument("--shorten", action="store_true")
    cli.add_argument(
        "--inputs", type=Path, help="prepared directory to run after the build"
    )
    cli.add_argument("--route", choices=ROUTES)
    args = cli.parse_args()
    folder = args.workspace.resolve()
    prepare(folder, args.shorten)
    build(folder)
    if args.inputs:
        exe = (
            folder
            / "target/release/examples"
            / (Path(SOURCE).stem + (".exe" if os.name == "nt" else ""))
        )
        for route in [args.route] if args.route else ROUTES:
            solve(args.inputs.resolve(), exe, route)
