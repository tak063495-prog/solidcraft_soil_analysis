"""Create a self-contained Windows x64 comparison and rerun kit."""

import csv
import json
import shutil
import sys
import zipfile
from pathlib import Path

import numpy as np
from cell_grid import HERE, build, cell_audit, surface

read, sha = cell_audit.read, cell_audit.sha


def export(source, exe, folder):
    if not __debug__:
        raise RuntimeError("enable assertions")
    archive = folder.with_suffix(".zip")
    digest = archive.with_suffix(".zip.sha256")
    if archive.exists() or digest.exists():
        raise FileExistsError(archive)
    folder.mkdir(parents=True)
    report = read(HERE / "nc-results.json")
    chosen = report["layouts"]["inward-2"]
    overlay = read(HERE / "overlay.json")
    slope = read(HERE / "griffiths.json")
    contact = HERE.parent / "2026-12-12-contact-trace/contact-travel"
    history = read(contact / "transport-856.json")
    assert history["prior"] == sha(contact / "chain-855.json")
    chain = read(contact / "chain-855.json")
    rows = [*chosen["runs"], report["reference"]]
    assert overlay["artifacts"] == [a["artifact"] for a in rows[1:]]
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
            job = source / f"inward-2-{level}"
            assert sha(job / "result.json") == row["artifact"]
            assert row["provenance"]["solver_binary_sha256"] == sha(exe)
            case = folder / "examples" / str(row["elements"])
            case.mkdir(parents=True)
            for part, expected in zip(
                ("mesh", "ground", "case"), build("inward", level, 0.125), strict=True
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
        HERE / "nc-results.json",
        HERE / "overlay.json",
        HERE / "griffiths.json",
        contact / "chain-855.json",
        contact / "transport-856.json",
    ):
        shutil.copyfile(path, folder / path.name)
    shutil.copytree(HERE / "proofs", folder / "proofs")
    shutil.copyfile(exe, folder / "soil-fem-3d.exe")
    (folder / "Run.cmd").write_text(
        (HERE / "Run.cmd").read_text(encoding="ascii"), encoding="ascii", newline="\r\n"
    )
    data = {
        "cases": rows,
        "fields": fields,
        "layouts": report["layouts"],
        "overlay": overlay["stages"],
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
