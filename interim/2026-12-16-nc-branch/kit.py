"""Package verified NC-01 jobs and offline viewer. No analysis data is edited."""

import csv
import json
import shutil
import sys
import zipfile
from pathlib import Path

from evidence import HERE, diagnose, read, sha

NAMES = {
    "replica": ("original", "元の条件", "底面9点"),
    "q4": ("order4", "元の条件", "底面9点"),
    "q5": ("order5", "元の条件", "底面9点"),
    "base-split": ("bottom", "底面を全面固定", "底面25点"),
    "supported": ("supported", "側面支持を追加", "底面25点・下層側面"),
    "support4": ("supported4", "側面支持を追加", "底面25点・下層側面"),
    "support5": ("supported5", "側面支持を追加", "底面25点・下層側面"),
    "coarse3": ("coarse3", "粗いメッシュの比較", "底面全体・下層側面"),
    "coarse4": ("coarse4", "粗いメッシュの比較", "底面全体・下層側面"),
    "coarse5": ("coarse5", "粗いメッシュの比較", "底面全体・下層側面"),
}


def save(path, data):
    path.write_text(
        json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )


def render(folder, source):
    html = (HERE / "viewer.html").read_text(encoding="utf-8")
    blob = json.dumps(
        source, allow_nan=False, ensure_ascii=False, separators=(",", ":")
    ).replace("<", r"\u003c")
    assert html.count("__DATA__") == 1
    (folder / "index.html").write_text(
        html.replace("__DATA__", blob), encoding="utf-8", newline="\n"
    )


def package(root, old, folder):
    if not __debug__:
        raise RuntimeError("Checks required")
    record = read(HERE / "record.json")
    limits = read(HERE / "limits.json")
    for k in ("replica", "q4", "q5"):
        assert limits[k]["single_step"]["source"] == record["jobs"][k]["artifact"]
    assert limits["replay"]["artifact"] == sha(root / "predicted.json")
    exe = root / "soil-fem-3d.exe"
    assert sha(exe) == record["solver"]
    archive = folder.with_suffix(".zip")
    checksum = archive.with_suffix(".zip.sha256")
    if archive.exists() or checksum.exists():
        raise FileExistsError(archive)
    folder.mkdir()
    shutil.copyfile(exe, folder / exe.name)
    # Keep the diagnostic replay independent of the ten staged jobs. Pin
    # the exact input deck, first attempt history, candidate and executable.
    retry = folder / "retry"
    retry.mkdir()
    predictor = root / "nc_predictor.exe"
    assert sha(predictor) == limits["replay"]["solver"]
    shutil.copyfile(predictor, retry / predictor.name)
    assert sha(root / "q4/incomplete.json") == limits["replay"]["source"]
    assert sha(root / "fixedq4/report.json") == limits["q4"]["single_step"]["record"]
    assert sha(root / "fixedq4/fixed.json") == limits["q4"]["single_step"]["snapshot"]
    shutil.copyfile(root / "q4/incomplete.json", retry / "incomplete.json")
    shutil.copytree(root / "q4/inputs", retry / "inputs")
    for f in ("fixed.json", "report.json"):
        shutil.copyfile(root / "fixedq4" / f, retry / f)
    (folder / "Run.cmd").write_text(
        (HERE / "Run.cmd").read_text(encoding="ascii"), encoding="ascii", newline="\r\n"
    )
    for f in ("record.json", "limits.json", "Run.ps1", "USAGE.ja.txt"):
        shutil.copyfile(HERE / f, folder / f)
    jobs = []
    dest = folder / "examples"
    dest.mkdir()
    (folder / "diagnoses").mkdir()
    for k, (alias, name, support) in NAMES.items():
        src = (old if k == "base-split" else root) / k
        result = record["jobs"][k]
        report = diagnose(exe, src)
        assert result["artifact"] == report["artifact_sha256"]
        assert result["history"] == sha(src / "progress.jsonl")
        assert result["accepted"] == report["stages"][-1]["accepted_progress"]
        job = {
            "alias": alias,
            "name": name,
            "support": support,
            "points": result["order"] ** 3,
            "analysis": report,
            "force": result["force"],
        }
        job["elements"] = 12 if k.startswith("coarse") else 96
        jobs.append(job)
        save(folder / "diagnoses" / (alias + ".json"), report)
        (dest / alias).mkdir()
        for f in ("mesh.json", "ground.json", "case.json"):
            shutil.copyfile(src / "inputs" / f, dest / alias / f)
    data = {}
    with (folder / "paths.csv").open("x", encoding="utf-8", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(
            [
                "case",
                "sample",
                "arc_length_m",
                "removal_fraction",
                "min_sampled_J",
                "bernstein_lower",
                "force",
                "linear",
            ]
        )
        for k, meta in record["paths"].items():
            path = root / k / "path.jsonl"
            assert sha(path) == meta["history"]
            origin = read(root / k / "input.json")
            assert origin["job_id"] == meta["job"]
            rows = [[0, origin["origin"], origin["geometry"]["lower"]]]
            for line in path.read_bytes().splitlines():
                r = json.loads(line)
                rows.append([r["distance"], r["progress"], r["lower"]])
                writer.writerow(
                    [
                        k,
                        r["number"],
                        r["distance"],
                        r["progress"],
                        r["min_j"],
                        r["lower"],
                        r["force"],
                        r["linear"],
                    ]
                )
            assert len(rows) == meta["points"] + 1
            data[k] = {"rows": rows, "final": meta["final"]["geometry"]}
    render(
        folder,
        {
            "jobs": jobs,
            "paths": data,
            "gaps": record["max_displacement_gap_m"],
            "spatial": record["spatial"],
            "limits": limits,
        },
    )
    files = sorted(f for f in folder.rglob("*") if f.is_file())
    manifest = folder / "SHA256SUMS.txt"
    manifest.write_text(
        "".join(f"{sha(f)}  {f.relative_to(folder).as_posix()}\n" for f in files),
        encoding="ascii",
        newline="\n",
    )
    with zipfile.ZipFile(archive, "x", compression=zipfile.ZIP_DEFLATED) as z:
        for path in [*files, manifest]:
            z.write(path, path.relative_to(folder.parent))
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        assert all(
            z.read(path.relative_to(folder.parent).as_posix()) == path.read_bytes()
            for path in [*files, manifest]
        )
    checksum.write_text(
        f"{sha(archive)}  {archive.name}\n", encoding="ascii", newline="\n"
    )
    print(archive, len(files) + 1, sha(archive))


if __name__ == "__main__":
    package(*map(Path, sys.argv[1:]))
