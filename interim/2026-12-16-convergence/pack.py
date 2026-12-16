"""Create a self-contained Windows x64 comparison and rerun kit."""

import csv
import json
import shutil
import sys
import zipfile
from pathlib import Path

import numpy as np
from layers import HERE, PRIOR, build, cell_audit, model, surface

read, sha = cell_audit.read, cell_audit.sha


def section_samples(plane):
    source = read(HERE.parents[1] / "tests/data/griffiths_2d_reference.json")
    target = np.array(source["displacement_xz_m"])
    nodes = np.array(source["nodes"])[:, :3]
    fields = {}
    for key, item in plane["results"].items():
        path = HERE / "plane-data" / item["file"]
        assert sha(path) == item["sha256"]
        with np.load(path, allow_pickle=False) as case:
            assert case["progress"][-1, 0] == 1
            ids = case["ids"]
            np.testing.assert_allclose(
                case["coords"][ids], nodes[:, 1:], atol=1e-12, rtol=0
            )
            disp = np.zeros_like(case["free"], dtype=float)
            disp[case["free"]] = case["u"][-1]
            vectors = disp.reshape(-1, 2)[ids]
        diff = np.linalg.norm(vectors - target, axis=1)
        assert (
            nodes[diff.argmax(), 0] == item["max_node"]
            and abs(np.linalg.norm(diff) / np.linalg.norm(target) - item["relative_l2"])
            < 1e-12
        )
        fields[key] = (1000 * vectors).round(9).tolist()
    return {
        "nodes": nodes.round(9).tolist(),
        "target": (1000 * target).round(9).tolist(),
        "results": fields,
    }


def export(source, old, exe, folder):
    if not __debug__:
        raise RuntimeError("enable assertions")
    archive = folder.with_suffix(".zip")
    digest = archive.with_suffix(".zip.sha256")
    if archive.exists() or digest.exists():
        raise FileExistsError(archive)
    folder.mkdir(parents=True)
    report = read(PRIOR / "nc-results.json")
    previous = report["layouts"]["inward-2"]
    chosen = read(HERE / "pressure.json")["z3-7-12"]
    seam = read(HERE / "seam.json")
    slope = read(PRIOR / "griffiths.json")
    plane = read(HERE / "plane-data/plane.json")
    pairs = []
    comparisons = []
    for name, key, r in [
        ("96 → 768", "inward-2", previous),
        ("192 → 1,536", "z3-7-12", chosen),
    ]:
        assert [v["artifact"] for v in seam[key]["cases"]] == [
            v["artifact"] for v in r["runs"]
        ]
        volume = read((PRIOR if key == "inward-2" else HERE) / "overlay.json")
        assert volume["artifacts"] == [
            r["runs"][1]["artifact"],
            report["reference"]["artifact"],
        ]
        comparisons.append(
            {
                "elements": r["runs"][1]["elements"],
                "stages": volume["stages"],
                "seam": seam[key]["cases"][1]["peaks_vs_2592"],
            }
        )
        pairs.append(
            {
                "name": name,
                "seam": seam[key],
                "peaks": r["peaks"],
                "volume": r["volume"],
            }
        )
    contact = HERE.parent / "2026-12-12-contact-trace/contact-travel"
    proof = contact / "refined-856.json"
    chain = read(proof)
    assert read(contact / "transport-857.json")["prior"] == sha(proof)
    slip = []
    all_steps = [read(HERE / ("cert" + side + ".json")) for side in ("plus", "minus")]
    for key in ("p8", "4", "5", "6"):
        samples = []
        for direction in all_steps:
            section = direction[key]
            assert section["source"]["chain"] == sha(proof)
            assert [v["step"] for v in section["steps"]] == list(range(830, 857))
            samples.extend(section["steps"])
        slip.append(
            {
                "key": "P8" if key == "p8" else "d" + key,
                "field": max(x["field"]["upper_ppb"] for x in samples),
                "signed": max(x["signed"]["upper_ppb"] for x in samples),
                "count": sum(x["field"]["status"] == "below" for x in samples),
            }
        )
    rows = [*chosen["runs"], report["reference"]]
    grid = np.linspace(0, 1, 97)
    xy = np.array([(x, y) for y in grid[::-1] for x in grid])
    fields = []
    with (folder / "results.csv").open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "elements",
                "stage",
                "accepted",
                "rejected",
                "force",
                "settlement_mm",
                "reaction_z_kn",
                "min_J",
            ]
        )
        for level, row in enumerate(rows, 1):
            job = source / f"z3-7-12_{level}" if level < 3 else old / "inward-2-3"
            assert sha(job / "result.json") == row["artifact"]
            assert row["provenance"]["solver_binary_sha256"] == sha(exe)
            case = folder / "examples" / str(row["elements"])
            case.mkdir(parents=True)
            for part, expected in zip(
                ("mesh", "ground", "case"),
                model("z3-7-12", level) if level < 3 else build("inward", level, 0.125),
                strict=True,
            ):
                path = job / "inputs" / (part + ".json")
                assert read(path) == expected
                shutil.copyfile(path, case / path.name)
            faces = surface.surface(
                read(case / "mesh.json"), read(job / "result.json"), row
            )
            field = surface.interpolate(faces, xy)
            fields.append(np.rint(field * 1e9).astype(int).T.tolist())
            for s, x in zip(row["stages"], row["frames"], strict=True):
                writer.writerow(
                    [
                        row["elements"],
                        s["name"],
                        s["accepted"],
                        s["rejected"],
                        x["force"],
                        x["mean_settlement_mm"],
                        x["reaction_kn"][2],
                        x["min_j_bound"],
                    ]
                )
    for path in (
        HERE / "pressure.json",
        HERE / "overlay.json",
        HERE / "seam.json",
        HERE / "plane-data/plane.json",
        HERE / "plane-data/matched.json",
        HERE / "plane-data/attempts.json",
        HERE / "plane-data/cutbacks.json",
        PRIOR / "nc-results.json",
        PRIOR / "griffiths.json",
        proof,
        contact / "transport-857.json",
        contact / "feedback-857.json",
        HERE / "certplus.json",
        HERE / "certminus.json",
    ):
        shutil.copyfile(path, folder / path.name)
    shutil.copytree(PRIOR / "proofs", folder / "proofs")
    shutil.copyfile(exe, folder / "soil-fem-3d.exe")
    (folder / "Run.cmd").write_text(
        (PRIOR / "Run.cmd")
        .read_text(encoding="ascii")
        .replace("768", "1536")
        .replace("96", "192"),
        encoding="ascii",
        newline="\r\n",
    )
    data = {
        "cases": rows,
        "fields": fields,
        "pairs": pairs,
        "comparisons": comparisons,
        "plane": plane,
        "attempts": read(HERE / "plane-data/attempts.json"),
        "samples": section_samples(plane),
        "slip": slip,
        "slope": slope,
        "residual": [chain["sides"][s]["after"]["upper"] for s in ("plus", "minus")],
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
        for path in files():
            z.write(path, path.relative_to(folder.parent))
    digest.write_text(f"{sha(archive)}  {archive.name}\n", encoding="ascii")
    print(digest.read_text())


if __name__ == "__main__":
    export(*map(Path, sys.argv[1:]))
