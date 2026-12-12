"""Install the pinned Windows portable archive alongside the tracked README."""

import argparse
import hashlib
import json
import shutil
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
CLI = "solidcraft-cli.exe"


def verify_path(path):
    if path.is_symlink() or path.is_junction():
        raise ValueError(f"Refusing linked installation path: {path}")


def digest(stream):
    return hashlib.file_digest(stream, "sha256").hexdigest()


def install(archive, tools, lock):
    version = lock["version"]
    name = f"solidcraft-{version}-windows-x64-portable"
    parent = tools / f"solidcraft-{version}"
    target = parent / name
    # Use the same open archive for verification and extraction.
    with archive.open("rb") as stream:
        if digest(stream) != lock["sha256"]:
            raise ValueError("SolidCraft SHA256 mismatch")
        stream.seek(0)
        with ZipFile(stream) as source:
            members = {}
            for info in source.infolist():
                prefix, sep, leaf = info.filename.partition("/")
                if (
                    prefix != name
                    or not sep
                    or not leaf
                    or leaf in (".", "..")
                    or any(c in leaf for c in "/\\:")
                    or leaf in members
                ):
                    raise ValueError(
                        f"Unexpected portable archive entry: {info.filename}"
                    )
                members[leaf] = info
            if CLI not in members or "README.md" not in members:
                raise ValueError("Incomplete SolidCraft archive")
            # A new checkout already contains README.md. Compare all existing
            # entries before creating anything. Never overwrite local files.
            for directory in (tools, parent, target):
                verify_path(directory)
            if parent.exists() and any(p != target for p in parent.iterdir()):
                raise ValueError(f"Unexpected content in {parent}")
            present = set()
            if target.exists():
                for path in target.iterdir():
                    verify_path(path)
                    if path.name not in members or not path.is_file():
                        raise ValueError(f"Unexpected file: {path}")
                    with (
                        source.open(members[path.name]) as packed,
                        path.open("rb") as current,
                    ):
                        if path.name == "README.md":
                            same = current.read().replace(
                                b"\r\n", b"\n"
                            ) == packed.read().replace(b"\r\n", b"\n")
                        else:
                            same = digest(current) == digest(packed)
                        if not same:
                            raise ValueError(
                                f"Existing file differs from the pinned archive: {path}"
                            )
                    present.add(path.name)
            target.mkdir(parents=True, exist_ok=True)
            # Install the program used by the pipeline last.
            for leaf in sorted(members.keys() - present, key=lambda f: (f == CLI, f)):
                with (
                    source.open(members[leaf]) as packed,
                    (target / leaf).open("xb") as output,
                ):
                    shutil.copyfileobj(packed, output)
    return target / CLI


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    config = json.loads((ROOT / "sources.lock.json").read_bytes())
    print(install(args.archive, ROOT / "tools", config["solidcraft_binary"]))
