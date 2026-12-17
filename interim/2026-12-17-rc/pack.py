"""Bundle numerical checks for the additional beta cases, without executables."""

import argparse
import gzip
import hashlib
import json
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def files(work, surface):
    paired = json.loads((HERE / "pairs.json").read_bytes())["paths"]
    extra = json.loads((HERE / "fixed.json").read_bytes())
    contact = json.loads((HERE / "fields.json").read_bytes())
    refs = json.loads(gzip.decompress((HERE / "displacement.json.gz").read_bytes()))[
        "surface"
    ]
    expected = {
        name + ".npz": record["sha256"]
        for name, record in {**paired, **extra["staged"]}.items()
    }
    expected.update(
        {record["name"] + ".npz": record["sha256"] for record in extra["cases"]}
    )
    expected.update(contact)
    for name, h in expected.items():
        path = work / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != h:
            raise ValueError(f"unexpected record {name}")
        yield name, path
    for side in ("plus", "minus"):
        name = f"surface-{side}.npz"
        if hashlib.sha256((surface / name).read_bytes()).hexdigest() != refs[side]:
            raise ValueError(f"unexpected adaptive history {side}")
        yield name, surface / name
        for name in (
            f"ep870{side}.json",
            f"ep870{side}.depth-9.json",
            f"ep870{side}.depth-15.json",
            f"fb871{side}.json",
            f"cert870/cert{side}.json",
        ):
            yield name, work / name
    yield "elastic.json", work / "release/elastic/elastic.json"
    for name in ("two_layers", "swapped", "confined"):
        for file in (
            "ground.json",
            "stages.json",
            "mesh.json",
            "stages.csv",
            "result.html",
            "stage-results.json",
        ):
            key = f"{name}/{file}"
            yield "elastic/" + key, work / "release/elastic" / key


def pack(work, surface, out):
    sources = dict(files(work, surface))
    manifest = {
        key: hashlib.sha256(path.read_bytes()).hexdigest()
        for key, path in sources.items()
    }
    with zipfile.ZipFile(
        out, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=3
    ) as archive:
        for key, path in sources.items():
            archive.write(
                path,
                key,
                compress_type=zipfile.ZIP_STORED
                if key.endswith(".npz")
                else zipfile.ZIP_DEFLATED,
            )
        archive.writestr(
            "sha256.json", json.dumps(manifest, sort_keys=True, indent=2) + "\n"
        )
    with zipfile.ZipFile(out) as archive:
        if len(archive.namelist()) != len(sources) + 1 or any(
            hashlib.sha256(archive.read(k)).hexdigest() != h
            for k, h in manifest.items()
        ):
            raise ValueError("verification archive changed")
    print(out, len(sources), out.stat().st_size)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("work", "surface", "out"):
        p.add_argument(arg, type=Path)
    a = p.parse_args()
    pack(a.work, a.surface, a.out)
