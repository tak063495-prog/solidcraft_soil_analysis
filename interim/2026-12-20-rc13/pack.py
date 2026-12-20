"""Archive the additional verification data for 2.13 without executables."""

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

    prev = HERE.parent / "2026-12-20-rc10"
    sources = {"past-mid": local("passed")["sha256"]}
    sources.update(
        {f"extra-{first}": item["sha256"] for first, item in local("later").items()}
    )
    for key in ("baseA", "deep"):
        doc = local(f"directional-{key}")
        sources[key] = doc["source"]
        sources[f"probe-{key}-0"] = doc["directions"][key]["sha256"]
        sources[f"sample-{key}"] = doc["sample"]
    for side in ("plus", "minus"):
        sources["reference-" + side] = json.loads(
            (prev / "reference.json").read_bytes()
        )[side]["sha256"]
        sources["split8" + side] = local("split8" + side)["sha256"]
    for name, digest in sources.items():
        path = work / (name + ".npz")
        if sha(path) != digest:
            raise ValueError("different history " + name)
        yield path.name, path
    travel = HERE.parent / "2026-12-12-contact-trace/contact-travel"
    for step, label in ((883, "mid883"),):
        feedback = json.loads((travel / f"feedback-{step}.json").read_bytes())
        for side, doc in feedback.items():
            path = work / f"{label}{side}.json.gz"
            if (
                hashlib.sha256(gzip.decompress(path.read_bytes())).hexdigest()
                != doc["operators"]
            ):
                raise ValueError("different derivative")
            yield path.name, path
    for side in ("plus", "minus"):
        probe = work / f"surface-{side}.npz"
        yield probe.name, probe
        for prefix in ("term883", "accepted"):
            path = work / f"{prefix}{side}.json"
            yield path.name, path
        for depth in (9, 14):
            key = f"ep883{side}.depth-{depth}.json"
            yield key, work / key
    preview = local("preflight")
    if preview["step"] != 884 or not preview["history_only"]:
        raise ValueError("wrong preflight")
    for side, row in preview["sides"].items():
        term = work / f"term884{side}.json"
        derivative = work / f"mid884{side}.json.gz"
        if (
            sha(term) != row["terminal_sha256"]
            or hashlib.sha256(gzip.decompress(derivative.read_bytes())).hexdigest()
            != row["operators"]
        ):
            raise ValueError("wrong preflight inputs")
        for path in (derivative, term):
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
