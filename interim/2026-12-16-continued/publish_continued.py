"""Build the offline report and, optionally, zip the independently checkable artifacts."""

import argparse
import hashlib
import json
import math
import re
import shutil
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile

HERE = Path(__file__).resolve().parent
TRAVEL = HERE.parent / "2026-12-12-contact-trace" / "contact-travel"
MESH = "3b821a766f2c29769e03db682b286e3ab5c6721910375bea1e1ce454b88c453e"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(ok, why):
    if not ok:
        raise ValueError(why)


def report():
    results = json.loads((HERE / "slip.json").read_bytes())
    end = results["last"]
    require(end == 861, "unsupported step")
    transfer = json.loads((TRAVEL / "transport-862.json").read_bytes())
    response = json.loads((TRAVEL / "feedback-862.json").read_bytes())
    require(
        transfer["step"] == 862 and transfer["prior"] == results["chain"],
        "different incoming history",
    )
    incoming = []
    for side in ("plus", "minus"):
        proof = response[side]
        require(
            proof["step"] == 862
            and proof["side"] == side
            and proof["prior"] == results["chain"]
            and proof["original"] == transfer["sides"][side]["history_upper"]
            and 0 <= proof["history_upper"] < proof["original"],
            "invalid response",
        )
        incoming.append(proof["history_upper"])
    contacts = []
    head = results["chain"]
    for k in range(end, 857, -1):
        src = TRAVEL / f"fixed-{k}.json"
        require(head == digest(src), "changed history")
        d = json.loads(src.read_bytes())
        head = d["prior"]
        require(d["step"] == k and d["units"] == 10**18, "wrong record")
        for s, name in [("minus", "負"), ("plus", "正")]:
            r = d["sides"][s]
            a = r["after"]
            require(
                r["fixed_correction"]
                and a["status"] == "below"
                and 0 <= a["upper"] < 10**8
                and 0 <= r["factor_ppb"] < 10**9,
                "unverified contact",
            )
            contacts.append(
                [k, name, a["history_upper"], a["upper"], r["corrected_error_upper"]]
            )
    require(head == digest(TRAVEL / "refined-857.json"), "wrong base")
    slope = json.loads((HERE / "slope.json").read_bytes())
    rows = slope["history"]
    r = slope["rust"]
    require(
        slope["mode"] == "fixed"
        and not slope["midpoints"]
        and slope["diagonal"] == "original"
        and slope["mesh"] == MESH
        and slope["elements"] == 6400
        and slope["points_per_element"] == 3,
        "wrong model",
    )
    require(
        r["increments"] == len(rows)
        and r["progress"] == rows[-1][0]
        and ("relative_l2" in slope) == (r["progress"] == 1.0),
        "incomplete verification",
    )
    require(
        0 <= r["reaction_error_kn"] < 1e-6
        and 0 <= r["relative_free_residual"] < 1e-9
        and 0 <= r["stress_error_kpa"] < 1e-8,
        "invalid replay",
    )
    p = 0.0
    for q, f, u, g in rows:
        require(
            p < q <= 1.0
            and q - p <= 1 / 16
            and f == 1.35
            and math.isfinite(u)
            and u >= 0
            and 0 <= g < 1e-9,
            "invalid increment",
        )
        p = q
    return {
        "contacts": contacts[::-1],
        "end": end,
        "slope": slope,
        "incoming": incoming,
    }


def publish(out, raw=None):
    data = report()
    text = json.dumps(data, allow_nan=False).replace("<", "\\u003c")
    page = (HERE / "view.html").read_text(encoding="utf8").replace("__REPORT__", text)
    archive = out.with_suffix(".zip")
    raw_zip = out.with_name(out.name + "-Data.zip")
    require(
        not out.exists() and not archive.exists() and not (raw and raw_zip.exists()),
        "select a new path",
    )
    paths = [
        HERE / n
        for n in (
            "slip.json",
            "slope.json",
            "README.ja.md",
            "prefix.json",
            "switch.json",
            "sym16.audit.json",
            "vert16.audit.json",
        )
    ]
    paths.extend(TRAVEL / f"fixed-{i}.json" for i in range(858, data["end"] + 1))
    paths.extend(
        TRAVEL / f"{name}-{i}.json"
        for i in (860, 861, 862)
        for name in ("transport", "feedback")
    )
    files = {}
    if raw:
        folder, fields, checkpoint, prefix = raw
        require(
            digest(checkpoint) == data["slope"]["sha256"], "different slope checkpoint"
        )
        files.update({"original.npz": checkpoint, "prefix.npz": prefix})
        for side in ("plus", "minus"):
            files[f"surface-{side}.npz"] = fields / f"surface-{side}.npz"
            for j in (861, 862):
                files[f"fb{j}{side}.json"] = folder / f"fb{j}{side}.json"
            for n in range(860, data["end"] + 1):
                files[f"ep{n}{side}.json"] = folder / f"ep{n}{side}.json"
                files[f"cert{n}/cert{side}.json"] = folder / f"cert{n}/cert{side}.json"
        require(all(p.is_file() for p in files.values()), "missing data")
    out.mkdir()
    for src in paths:
        if src.suffix == ".md":
            text = src.read_text(encoding="utf8").replace(
                "../2026-12-12-contact-trace/contact-travel/", ""
            )
            text = re.sub(r"\[([^\]]+)\]\(\.\./([^)]+)\)", r"\1 (`interim/\2`)", text)
            (out / src.name).write_text(text, encoding="utf8", newline="\n")
        else:
            shutil.copyfile(src, out / src.name)
    (out / "index.html").write_text(page, encoding="utf8", newline="\n")
    with ZipFile(archive, "x", compression=ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):
            z.write(p, p.name)
    if raw:
        with ZipFile(raw_zip, "x") as z:
            for name, src in files.items():
                z.write(
                    src,
                    name,
                    compress_type=ZIP_STORED if name.endswith("npz") else ZIP_DEFLATED,
                )
            z.writestr(
                "sha256.txt",
                "".join(f"{digest(src)}  {name}\n" for name, src in files.items()),
            )
    print(archive)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument(
        "--raw", type=Path, nargs=4, metavar=("DIR", "FIELDS", "ORIGINAL", "PREFIX")
    )
    args = parser.parse_args()
    publish(args.folder, args.raw)
