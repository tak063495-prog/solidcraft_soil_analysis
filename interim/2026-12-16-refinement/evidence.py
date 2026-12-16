"""Keep full nodal histories separate from the lightweight Windows UI."""

import hashlib
import json
import sys
import zipfile
from pathlib import Path

from graded import LAST


def sha(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def create(root, dest):
    data = {
        "slope.json",
        "contact.json",
        "plus.csv",
        "minus.csv",
        "plus.normal.json",
        "minus.normal.json",
    }
    slope = json.loads((root / "slope.json").read_bytes())
    contact = json.loads((root / "contact.json").read_bytes())
    files = {n: (root / n, sha(root / n)) for n in data}
    for k, row in slope["paths"].items():
        directory = LAST / "plane-data" if k.startswith("sl") else root
        files[k + ".npz"] = (directory / (k + ".npz"), row["sha256"])
    for side in ("plus", "minus"):
        for level in ("seven", "eight"):
            name = level + side
            proof = name + ".verified.npz"
            files[name + ".npz"] = (
                root / (name + ".npz"),
                contact[side][level]["sha256"],
            )
            files[proof] = (root / proof, sha(root / proof))
    for name, (file, digest) in files.items():
        if sha(file) != digest:
            raise ValueError(name)
    with zipfile.ZipFile(
        dest, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=3
    ) as z:
        lines = []
        for name, (file, digest) in sorted(files.items()):
            z.write(file, name)
            lines.append(f"{digest}  {name}\n")
        z.writestr("SHA256SUMS.txt", "".join(lines))
    with zipfile.ZipFile(dest) as z:
        for name, (_, digest) in files.items():
            if hashlib.sha256(z.read(name)).hexdigest() != digest:
                raise ValueError(name)
    dest.with_suffix(".zip.sha256").write_text(
        f"{sha(dest)}  {dest.name}\n", encoding="ascii"
    )
    print(dest, dest.stat().st_size)


if __name__ == "__main__":
    create(*map(Path, sys.argv[1:]))
