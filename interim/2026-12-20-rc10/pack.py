"""Archive the additional verification data for 2.10 without executables."""

import argparse
import gzip
import hashlib
import json
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def inputs(work):
    def local(key):
        return json.loads((HERE / (key + ".json")).read_bytes())

    sources = local("turning")["sha256"]
    sources["roots"] = local("roots")["sha256"]
    for key, record in local("after").items():
        sources["from-" + key] = record["sha256"]
    for side in ("plus", "minus"):
        sources["reference-" + side] = local("reference")[side]["sha256"]
        sources["fine" + side] = local("whole-" + side)["reference"]
        sources["cycle" + side] = local("whole-" + side)["sha256"]
        sources["split8" + side] = local("split8" + side)["sha256"]
    for name, digest in sources.items():
        path = work / (name + ".npz")
        if sha(path) != digest:
            raise ValueError("different history " + name)
        yield path.name, path
    travel = HERE.parent / "2026-12-12-contact-trace/contact-travel"
    for step in (879, 880):
        feedback = json.loads((travel / f"feedback-{step}.json").read_bytes())
        for side, row in feedback.items():
            path = work / f"dest{step}{side}.json.gz"
            if (
                hashlib.sha256(gzip.decompress(path.read_bytes())).hexdigest()
                != row["operators"]
            ):
                raise ValueError("different derivative")
            yield path.name, path
            for suffix in ("", ".depth-9", ".depth-14"):
                key = f"ep{step}{side}{suffix}.json"
                yield key, work / key
            if step == 880:
                path = work / f"accepted{side}.json"
                yield path.name, path
            if step == 879:
                path = work / f"tail{side}.json.gz"
                yield path.name, path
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
