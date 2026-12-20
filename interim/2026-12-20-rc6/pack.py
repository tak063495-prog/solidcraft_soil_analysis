"""Archive the additional verification data for 2.6 without executables."""

import argparse
import hashlib
import json
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def inputs(work):
    data = json.loads((HERE / "paths.json").read_bytes())
    for key, item in data["paths"].items():
        p = work / (key + ".npz")
        if sha(p) != item["sha256"]:
            raise ValueError("different history " + key)
        yield p.name, p
    # Keep the original unsuccessful replays separate from the verified paths.
    for name, expected in {
        "initial1345.npz": "cab3bb9abf1d01aaac07f5feff94a37ca93de758d54cdca8d98de3cf31484a71",
        "rejectedJoint.npz": "0e6b77ed01fa38297c5ce7ed7df82c9c0d3f54a0f3d214af24d3a9aafc7dde56",
    }.items():
        if sha(work / name) != expected:
            raise ValueError("different diagnostic history " + name)
        yield "diagnostics/" + name, work / name
    for side in ("plus", "minus"):
        for key in (
            f"ep875{side}.json",
            f"ep875{side}.depth-9.json",
            f"ep875{side}.depth-15.json",
            f"cert875/cert{side}.json",
            f"fb876{side}.json",
        ):
            yield key, work / key
    for name in ("elastic", "plastic"):
        folder = work / "release" / name
        yield f"{name}/{name}.json", folder / (name + ".json")
        cases = json.loads((folder / (name + ".json")).read_bytes())["cases"]
        for case in cases:
            for fn in (
                "ground.json",
                "stages.json",
                "mesh.json",
                "stage-results.json",
                "result.html",
                "stages.csv",
            ):
                yield f"{name}/{case}/{fn}", folder / case / fn


def pack(work, out):
    items = dict(inputs(work))
    manifest = {k: sha(p) for k, p in items.items()}
    with zipfile.ZipFile(
        out, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=3
    ) as z:
        for name, path in items.items():
            z.write(
                path,
                name,
                compress_type=zipfile.ZIP_STORED
                if name.endswith(".npz")
                else zipfile.ZIP_DEFLATED,
            )
        z.writestr("sha256.json", json.dumps(manifest, sort_keys=True, indent=2) + "\n")
    with zipfile.ZipFile(out) as z:
        if (
            len(z.namelist()) != len(manifest) + 1
            or json.loads(z.read("sha256.json")) != manifest
            or any(
                hashlib.sha256(z.read(k)).hexdigest() != v for k, v in manifest.items()
            )
        ):
            raise ValueError("incomplete verification bundle")
    print(out, len(items), out.stat().st_size, sha(out))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    pack(args.work, args.out)
