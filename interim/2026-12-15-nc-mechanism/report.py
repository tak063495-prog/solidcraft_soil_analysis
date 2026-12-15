"""Make a self-contained offline report and independently runnable input decks."""

import csv
import hashlib
import json
import shutil
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).parent


def make(root, folder):
    data = json.loads((HERE / "record.json").read_bytes())
    jobs = data["jobs"]
    solver = root / "split.exe"
    folder.mkdir()
    names = ["orig-split", "half", "side9", "base-split", "side", "repeat-side"]
    for key in names:
        job = root / key
        meta = json.loads((job / "job.json").read_bytes())["binding"]
        assert meta["identity"] == jobs[key]["binding"]
        for file, stamp in meta["files_sha256"].items():
            assert hashlib.sha256((job / file).read_bytes()).hexdigest() == stamp
        assert (
            meta["identity"]["solver_binary_sha256"]
            == hashlib.sha256(solver.read_bytes()).hexdigest()
        )
        shutil.copytree(job / "inputs", folder / key)
    shutil.copyfile(solver, folder / "soil-fem-3d.exe")
    for key in ["record.json", "USAGE.ja.txt"]:
        shutil.copyfile(HERE / key, folder / key)
    paths = {}
    with (folder / "paths.csv").open("x", encoding="utf-8-sig", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(
            [
                "series",
                "index",
                "ds",
                "progress",
                "linear",
                "force",
                "arc",
                "slope",
                "sigma_min",
                "det_sign",
            ]
        )
        for key, summary in data["arcs"].items():
            f = root / key / "points.jsonl"
            assert hashlib.sha256(f.read_bytes()).hexdigest() == summary["history"]
            points = [json.loads(s) for s in f.read_bytes().splitlines()]
            assert len(points) == summary["points"]
            for p in points:
                writer.writerow(
                    [
                        key,
                        p["index"],
                        p["step"],
                        p["progress"],
                        p["linear"],
                        p["force"],
                        p["arc"],
                        p["slope"],
                        p["sigma_min"],
                        p.get("det_sign", ""),
                    ]
                )
            if "det_sign" in points[0]:
                paths[key] = [
                    [p["progress"], p["force"], p["sigma_min"]] for p in points
                ]
                assert all(p["cuts"] == 0 for p in points)
    payload = json.dumps(
        {"jobs": {key: jobs[key] for key in names}, "paths": paths}, allow_nan=False
    )
    text = (
        (HERE / "template.html")
        .read_text(encoding="utf-8")
        .replace("__DATA__", payload.replace("<", r"\u003c"))
    )
    (folder / "index.html").write_text(text, encoding="utf-8")
    archive = folder.with_suffix(".zip")
    with zipfile.ZipFile(archive, "x", zipfile.ZIP_DEFLATED) as out:
        for f in sorted(folder.rglob("*")):
            if f.is_file():
                out.write(f, f.relative_to(folder.parent))
    stamp = hashlib.sha256(archive.read_bytes()).hexdigest()
    archive.with_suffix(".zip.sha256").write_text(
        stamp + "  " + archive.name + "\n", encoding="ascii"
    )
    print(stamp, archive.stat().st_size)


if __name__ == "__main__":
    make(Path(sys.argv[1]), Path(sys.argv[2]))
