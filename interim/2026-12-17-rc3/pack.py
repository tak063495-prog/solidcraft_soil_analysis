"""Archive the additional verification data for 2.3 without executables."""

import argparse
import hashlib
import json
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def inputs(work):
    data = json.loads((HERE / "gravity.json").read_bytes())
    half = json.loads((HERE / "bisected.json").read_bytes())
    schedule = json.loads((HERE / "schedule.json").read_bytes())
    refined = json.loads((HERE / "refined130.json").read_bytes())
    for key, item in {
        "fine130": refined["refined"],
        **data["paths"],
        **schedule["paths"],
        "half124local": half["refined"],
    }.items():
        p = work / (key + ".npz")
        if sha(p) != item["sha256"]:
            raise ValueError("different history " + key)
        yield p.name, p
    for side in ("plus", "minus"):
        for key in (
            f"ep872{side}.json",
            f"ep872{side}.depth-9.json",
            f"ep872{side}.depth-14.json",
            f"cert872/cert{side}.json",
            f"fb873{side}.json",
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
