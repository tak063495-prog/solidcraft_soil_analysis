"""Build the offline pressure-cell demo from diagnosed jobs without copying raw histories."""

import csv
import json
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

from cell_audit import HERE, read, sha


def build(source, dest):
    if not __debug__:
        raise RuntimeError("run without -O")
    record = read(HERE / "record.json")
    surface = read(HERE / "surface.json")
    assert (
        surface["record_sha256"] == sha(HERE / "record.json")
        and surface["fields"].keys() == record["cases"].keys()
    )
    record["fields"] = surface["fields"]
    exe = source / "soil-fem-3d.exe"
    archive = dest.with_suffix(".zip")
    checksum = archive.with_suffix(".zip.sha256")
    if archive.exists() or checksum.exists():
        raise FileExistsError(archive)
    dest.mkdir(parents=True)
    shutil.copyfile(exe, dest / exe.name)
    shutil.copyfile(HERE / "record.json", dest / "record.json")
    shutil.copyfile(HERE / "surface.json", dest / "surface.json")
    with (dest / "surface.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            ["case", "x_m", "y_m", "initial_mm", "load_mm", "unload_mm", "excavated_mm"]
        )
        for k, trace in surface["fields"].items():
            for xy, values in zip(trace["xy"], trace["settlement_mm"], strict=True):
                writer.writerow([k, *xy, *values])
    (dest / "Run.cmd").write_text(
        (HERE / "Run.cmd").read_text(encoding="ascii"), encoding="ascii", newline="\r\n"
    )
    (dest / "diagnoses").mkdir()
    for k, recorded in (record["cases"] | record["open"]).items():
        job = source / k
        diagnosis = json.loads(
            subprocess.check_output([exe, "diagnose-stages-job", job])
        )
        assert diagnosis["artifact_sha256"] == recorded["artifact"]
        if k in record["cases"]:
            assert diagnosis["state"] == "succeeded" and recorded["provenance"][
                "solver_binary_sha256"
            ] == sha(exe)
        else:
            assert diagnosis["state"] == "failed"
        (dest / "diagnoses" / (k + ".json")).write_text(
            json.dumps(diagnosis, indent=2) + "\n", encoding="utf-8"
        )
        folder = dest / "examples" / k
        folder.mkdir(parents=True)
        for filename in ("case.json", "mesh.json", "ground.json"):
            shutil.copyfile(job / "inputs" / filename, folder / filename)
    with (dest / "results.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        table = csv.writer(stream)
        table.writerow(
            [
                "case",
                "tet10",
                "points_per_element",
                "stage",
                "accepted_increments",
                "reaction_z_kN",
                "mean_settlement_mm",
                "max_nodal_u_mm",
                "relative_residual",
                "minimum_J_bound",
            ]
        )
        for k, case in record["cases"].items():
            for frame, stage in zip(case["frames"], case["stages"], strict=True):
                table.writerow(
                    [
                        k,
                        case["elements"],
                        case["order"] ** 3,
                        frame["name"],
                        stage["accepted"],
                        frame["reaction_kn"][2],
                        frame["mean_settlement_mm"],
                        frame["max_u_mm"],
                        frame["force"],
                        frame["min_j_bound"],
                    ]
                )
    html = (HERE / "viewer.html").read_text(encoding="utf-8")
    blob = json.dumps(record, allow_nan=False, separators=(",", ":")).replace(
        "<", r"\u003c"
    )
    (dest / "index.html").write_text(
        html.replace("/*RECORD*/", blob), encoding="utf-8", newline="\n"
    )
    manifest = dest / "SHA256SUMS.txt"
    files = sorted(f for f in dest.rglob("*") if f.is_file())
    manifest.write_text(
        "".join(f"{sha(f)}  {f.relative_to(dest).as_posix()}\n" for f in files),
        encoding="ascii",
        newline="\n",
    )
    with zipfile.ZipFile(archive, "x", compression=zipfile.ZIP_DEFLATED) as z:
        for f in [*files, manifest]:
            z.write(f, f.relative_to(dest.parent))
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        for f in [*files, manifest]:
            assert z.read(f.relative_to(dest.parent).as_posix()) == f.read_bytes()
    checksum.write_text(
        f"{sha(archive)}  {archive.name}\n", encoding="ascii", newline="\n"
    )
    print(archive, sha(archive))


if __name__ == "__main__":
    build(*map(Path, sys.argv[1:]))
