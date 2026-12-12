"""Build the same isolated recontact experiment with the updated solver sources."""

import argparse
import io
import shutil
import subprocess
import tarfile
import tempfile
from contextlib import contextmanager
from pathlib import Path

from closing_root import apply_and_build, inventory
from uniform import (
    CAP,
    HERE,
    PIECES,
    ROOT,
    binary,
    copy_inputs,
    read,
    require,
    save,
    sha,
)

REVISION = "5bd066b4c1a6de8ee1740ace48f0109e133c38f7"
UPDATES = {"src/stages.rs", "src/joint_law.rs", "src/joint_semismooth.rs"}


@contextmanager
def pinned_inputs():
    """Recover the exact Rust inputs without switching or writing the checkout."""
    files = [
        "src",
        "examples/c01_methods.rs",
        "examples/c01_methods",
        "Cargo.toml",
        "Cargo.lock",
        "rust-toolchain.toml",
    ]
    raw = subprocess.check_output(
        [
            "git",
            "-c",
            "core.autocrlf=false",
            "archive",
            "--format=tar",
            REVISION,
            "--",
            *files,
        ],
        cwd=ROOT,
    )
    with tempfile.TemporaryDirectory() as tmp:
        reference = Path(tmp)
        with tarfile.open(fileobj=io.BytesIO(raw), mode="r:") as archive:
            archive.extractall(reference, filter="data")
        require(
            inventory(reference) == read(HERE / "current.json")["build"]["original"],
            "unverified C-01 sources",
        )
        yield reference


def prepare(work):
    require(work.is_relative_to((ROOT / "runs").resolve()), "private builds only")
    subprocess.run(
        [
            "git",
            "diff",
            "--quiet",
            REVISION,
            "--",
            "examples",
            "Cargo.lock",
            "Cargo.toml",
            "rust-toolchain.toml",
        ],
        cwd=ROOT,
        check=True,
    )
    base = work / "controls"
    with pinned_inputs() as reference:
        copy_inputs(base, reference)
        source = inventory(reference)
    for k in ("Cargo.toml", "Cargo.lock", "rust-toolchain.toml"):
        shutil.copyfile(base / k, work / k)
    for name in ("src", "examples"):
        shutil.copytree(base / name, work / name)
    controls = inventory(base)
    old = read(HERE / "root.json")["build"]
    require(
        {k for k, h in old["original"].items() if source[k] != h} == UPDATES,
        "unexpected revision delta",
    )
    meta = {
        "original": source,
        "compiled": controls,
        "cap": CAP,
        "pieces": PIECES,
        "revision": REVISION,
        "previous_sha256": sha(HERE / "root.json"),
        "proposal": "same_side_closing",
    }
    apply_and_build(base, work, meta)
    require(meta["compiled"] == inventory(work), "incomplete compiled inventory")
    require(
        {k for k, h in old["compiled"].items() if meta["compiled"][k] != h} == UPDATES,
        "unexpected source changes",
    )
    meta["driver_sha256"] = sha(binary(work))
    save(work / "build.json", meta)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    prepare(parser.parse_args().work.resolve())
