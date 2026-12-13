"""Build the original homogeneous MCC batch interface in a private target."""

import argparse
import io
import json
import os
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

from entry import INTERIM, require, sha

REVISION = "52648fce72dadee2f2bfb89c8cca0f108cb4d3b9"
SOURCE = INTERIM / "2026-11-25-remaining-p4/nc_homogeneous.rs"
DRIVER = "7da5e33d6cd0142262a62cb9a0538a178ad788d99cd88dd7ec18e30def23e144"
BINARY = "nc_batch.exe" if sys.platform == "win32" else "nc_batch"


def build(folder):
    root = INTERIM.parent
    require(
        folder.is_relative_to((root / "runs").resolve()) and not folder.exists(),
        "new folder under runs required",
    )
    require(
        sha(SOURCE.read_bytes().replace(b"\r\n", b"\n")) == DRIVER,
        "changed batch driver",
    )
    archive = subprocess.check_output(
        [
            "git",
            "-c",
            "core.autocrlf=false",
            "archive",
            "--format=zip",
            REVISION,
            "Cargo.toml",
            "Cargo.lock",
            "rust-toolchain.toml",
            "src",
            "examples/*.json",
        ],
        cwd=root,
    )
    crate = folder / "crate"
    crate.mkdir(parents=True)
    with zipfile.ZipFile(io.BytesIO(archive)) as package:
        package.extractall(crate)
    shutil.copyfile(SOURCE, crate / "examples/nc_batch.rs")
    subprocess.run(
        [
            "cargo",
            "build",
            "--offline",
            "--locked",
            "--release",
            "--example",
            "nc_batch",
        ],
        cwd=crate,
        env=dict(os.environ, CARGO_TARGET_DIR=str(crate / "target")),
        check=True,
    )
    shutil.copy2(crate / "target/release/examples" / BINARY, folder / BINARY)
    meta = {
        "source": REVISION,
        "driver": DRIVER,
        "binary": sha((folder / BINARY).read_bytes()),
    }
    with (folder / "build.json").open("x", encoding="utf8", newline="\n") as f:
        print(json.dumps(meta, indent=2), file=f)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    build(cli.parse_args().folder.resolve())
