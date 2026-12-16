"""Build a portable offline comparison and a runnable NC-01 set."""

import csv
import json
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import numpy as np
from graded import HERE, LAST, mesh
from rotation import check, generate

# isort: split
from layers import PRIOR, build, cell_audit, model, surface
from limit_proof import inspect

read, sha = cell_audit.read, cell_audit.sha


def save(path, value):
    path.write_text(
        json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )


def export(root, old, prior, exe, folder):
    if not __debug__:
        raise RuntimeError("enable assertions")
    archive = folder.with_suffix(".zip")
    digest = archive.with_suffix(".zip.sha256")
    if archive.exists() or digest.exists():
        raise FileExistsError(archive)
    folder.mkdir(parents=True)
    grid = np.linspace(0.0, 1.0, 97)
    xy = np.array([(x, y) for y in grid[::-1] for x in grid])
    rows = {}
    records = []
    original = read(LAST / "pressure.json")["z3-7-12"]["runs"]
    med = read(PRIOR / "nc-results.json")["reference"]
    cases = [
        ("192", old / "z3-7-12_1", original[0], model("z3-7-12", 1)),
        ("old", old / "z3-7-12_2", original[1], model("z3-7-12", 2)),
        ("2592", prior / "inward-2-3", med, build("inward", 3, 0.125)),
    ]
    for k in (
        "edge",
        "mild",
        "tight",
        "reference",
        "base",
        "corner",
        "align",
        "balanced",
    ):
        cases.append((k, root / k, read(root / (k + ".cell.json"))["case"], mesh(k)))
    signatures = read(HERE / "data" / "numerical.json")
    assert set(signatures) == {name for name, *_ in cases}
    verifier = folder / "fingerprint.exe"
    shutil.copyfile(root / "fingerprint.exe", verifier)
    save(folder / "numerical.json", signatures)
    for name, job, info, parts in cases:
        # Check the portable reader against independently computed Python digests.
        actual = json.loads(subprocess.check_output([verifier, job / "result.json"]))
        assert (
            actual == signatures[name] and actual["artifact_sha256"] == info["artifact"]
        )
        assert (
            sha(job / "result.json") == info["artifact"]
            and sha(exe) == info["provenance"]["solver_binary_sha256"]
        )
        dest = folder / "examples" / name
        dest.mkdir(parents=True)
        for kind, expected in zip(("mesh", "ground", "case"), parts, strict=True):
            src = job / "inputs" / (kind + ".json")
            assert read(src) == expected
            shutil.copyfile(src, dest / src.name)
        view = (
            surface.surface(parts[0], read(job / "result.json"), info)
            if name in ("192", "old", "2592")
            else read(root / (name + ".cell.json"))["face"]
        )
        np.testing.assert_array_equal(
            view["xy"],
            np.asarray(parts[0]["nodes"])[parts[0]["node_sets"]["Seam:a"], :2],
        )
        samples = surface.interpolate(view, xy)
        rows[name] = {
            "info": info,
            "field": np.rint(samples * 1e9).astype(int).T.tolist(),
            "surface": view,
        }
        for s, f in zip(info["stages"], info["frames"], strict=True):
            records.append(
                [
                    name,
                    info["elements"],
                    s["name"],
                    s["accepted"],
                    s["rejected"],
                    f["mean_settlement_mm"],
                    f["reaction_kn"][2],
                    f["force"],
                    f["min_j_bound"],
                ]
            )
    with (folder / "results.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(
            [
                "name",
                "elements",
                "stage",
                "accepted",
                "rejected",
                "mean_mm",
                "reaction_z_kN",
                "force_residual",
                "min_J",
            ]
        )
        w.writerows(records)
    comparisons = {}
    for name in (
        "old",
        "edge",
        "mild",
        "tight",
        "2592",
        "base",
        "corner",
        "align",
        "balanced",
    ):
        gap = read(root / (name + "-ref.json"))
        assert gap["artifacts"] == [
            rows[k]["info"]["artifact"] for k in (name, "reference")
        ]
        comparisons[name] = gap
    save(
        folder / "cells.json",
        {
            "results": {k: r["info"] for k, r in rows.items()},
            "comparisons": comparisons,
        },
    )
    shutil.copyfile(exe, folder / exe.name)
    (folder / "Run.cmd").write_text(
        (HERE / "Run.cmd").read_text(encoding="ascii"), encoding="ascii", newline="\r\n"
    )
    contact = read(root / "contact.json")
    for key, entry in contact.items():
        normal = read(root / (key + ".normal.json"))
        assert normal["source"] == sha(
            HERE.parent / "2026-12-12-contact-trace/normal_partial.rs"
        )
        for level in ("seven", "eight"):
            test = normal[level]
            assert test["sha256"] == entry[level]["sha256"]
            assert test["below"] == 4156 and test["max_ratio_atto"] < 10**8
        entry["normal"] = normal
    save(folder / "contact.json", contact)
    for key, entry in contact.items():
        csvfile = root / (key + ".csv")
        assert sha(csvfile) == entry["csv_sha256"] and entry["steps"] == 4156
        shutil.copyfile(csvfile, folder / csvfile.name)
        values = np.loadtxt(csvfile, delimiter=",", skiprows=1)
        np.testing.assert_array_equal(values[:, 0], np.arange(1, 4157))
        entry["samples"] = values[:, 1:4].round(7).tolist()
    section = read(root / "slope.json")
    save(folder / "slope.json", section)
    static = root / "proofs" / section["static"]["file"]
    if not static.exists():
        static = PRIOR / "proofs" / section["static"]["file"]
    assert inspect(static) == section["static"]
    shutil.copyfile(static, folder / static.name)
    assert check(generate()) == section["rotation"]
    save(folder / "rotation.json", generate())
    trace = HERE.parent / "2026-12-12-contact-trace/contact-travel"
    from slip_space import db

    step = 857
    assert sha(trace / "refined-857.json") == db.REFINED_857_HASH
    file = trace / f"refined-{step}.json"
    proof = read(file)
    assert proof["reference"] == sha(trace / f"chain-{step}.json")
    assert (
        proof["step"] == step
        and proof["units"] == 10**18
        and set(proof["sides"]) == {"plus", "minus"}
    )
    assert all(
        r["after"]["status"] == "below" and 0 < r["factor_ppb"] < 10**9
        for r in proof["sides"].values()
    )
    shutil.copyfile(file, folder / file.name)
    bounds = {s: r["after"]["upper"] for s, r in proof["sides"].items()}
    assert max(bounds.values()) < 100000000
    data = {
        "cells": rows,
        "signatures": signatures,
        "gaps": comparisons,
        "contact": contact,
        "slope": section,
        "bounds": bounds,
        "through": step,
    }
    html = (HERE / "index.html").read_text(encoding="utf8")
    blob = json.dumps(data, allow_nan=False, separators=(",", ":")).replace(
        "<", r"\u003c"
    )
    (folder / "index.html").write_text(html.replace("/*DATA*/", blob), encoding="utf8")

    def files():
        return sorted(p for p in folder.rglob("*") if p.is_file())

    (folder / "SHA256SUMS.txt").write_text(
        "".join(f"{sha(p)}  {p.relative_to(folder).as_posix()}\n" for p in files()),
        encoding="ascii",
        newline="\n",
    )
    with zipfile.ZipFile(
        archive, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=6
    ) as z:
        for p in files():
            z.write(p, p.relative_to(folder.parent))
    digest.write_text(f"{sha(archive)}  {archive.name}\n", encoding="ascii")
    print(digest.read_text())


if __name__ == "__main__":
    export(*map(Path, sys.argv[1:]))
