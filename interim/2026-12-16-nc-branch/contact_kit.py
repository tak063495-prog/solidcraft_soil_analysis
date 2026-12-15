"""Pack the gated C-01 example with the solver used for the convergence study."""

import hashlib
import json
import shutil
import sys
import zipfile
from pathlib import Path

from contact_record import HERE, LEVELS
from return_work import inspect


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def checked_cases(root):
    from contact import summarize

    decomposition = json.loads((HERE / "return.json").read_bytes())
    cases = {}
    for mode in ("graded16", "graded", "graded17", "graded18", "graded20", "post-open"):
        source = root / (mode + ".json")
        receipt = json.loads((HERE / ("c01-" + mode + ".json")).read_bytes())
        assert all(receipt[key] == v for key, v in summarize(source).items())
        assert inspect(root, mode) == decomposition[mode]
        data = json.loads(source.read_bytes())["trial"]
        assert data["common_coordinates"] == 1792
        assert data["cap"] == 1787 and receipt["peak_attempts"] <= 1787
        assert len(data["fields"]) == 22 and all(
            len(x["by_stage"]) == 7 for x in data["fields"].values()
        )
        assert (
            sum(
                item["meets"]
                for f in data["fields"].values()
                for item in f["by_stage"].values()
            )
            == receipt["by_stage"]
        )
        assert (
            sum(
                x < 0
                for windows in receipt["gaps"].values()
                for v in windows.values()
                for x in v
            )
            == receipt["smaller"]
        )
        assert receipt["candidate"] == (mode == "graded16")
        cases[mode] = {**receipt, "fields": data["fields"]}
    return cases


def pack(root, driver, folder):
    from contact import ARCHIVE, GROUND, GROUND_SHA, MESH, MESH_SHA, configuration

    if not __debug__:
        raise RuntimeError("verification requires assertions")
    assert (
        sha(driver) == ARCHIVE and sha(MESH) == MESH_SHA and sha(GROUND) == GROUND_SHA
    )
    cases = checked_cases(root)
    archive = folder.with_suffix(".zip")
    stamp = archive.with_suffix(".zip.sha256")
    if folder.exists() or archive.exists() or stamp.exists():
        raise FileExistsError(folder)
    (folder / "reference").mkdir(parents=True)
    for src, name in (
        (MESH, "mesh.json"),
        (GROUND, "ground.json"),
        (driver, "c01_methods.exe"),
        (HERE / "return.json", "return.json"),
        (HERE / "C01.ja.md", "C01.ja.md"),
    ):
        shutil.copyfile(src, folder / name)
    (folder / "C01.cmd").write_text(
        (HERE / "C01.cmd").read_text(encoding="ascii"), encoding="ascii", newline="\r\n"
    )
    for n in LEVELS:
        run = root / "graded16" / str(n)
        proof = cases["graded16"]["stamps"][str(n)]
        assert (
            sha(run / "input.json") == proof["input.json"]
            and proof["driver_sha256"] == ARCHIVE
        )
        assert json.loads((run / "input.json").read_bytes()) == configuration(
            n, "graded16"
        )
        path = HERE.parents[1] / "examples" / f"stages-c01-recontact-n{n}.json"
        assert json.loads(path.read_bytes()) == configuration(n, "graded16")
        assert sha(run / "result.json") == proof["result.json"]
        ref = json.loads((run / "result.json").read_bytes())
        assert ref["complete"] and ref["stop"] is None and len(ref["stages"]) == 7
        assert all(x["last_accepted"] == 1 for x in ref["stages"])
        shutil.copyfile(run / "input.json", folder / f"n{n}.json")
        shutil.copyfile(run / "result.json", folder / "reference" / f"n{n}.json")
    payload = json.dumps(cases, allow_nan=False, separators=(",", ":")).replace(
        "<", r"\u003c"
    )
    template = (HERE / "contact.html").read_text(encoding="utf-8")
    assert template.count("__CASES__") == 1
    (folder / "index.html").write_text(
        template.replace("__CASES__", payload), encoding="utf-8", newline="\n"
    )
    (folder / "comparison.json").write_text(
        json.dumps(cases, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    files = sorted(f for f in folder.rglob("*") if f.is_file())
    manifest = folder / "SHA256SUMS.txt"
    manifest.write_text(
        "".join(f"{sha(f)}  {f.relative_to(folder).as_posix()}\n" for f in files),
        encoding="ascii",
        newline="\n",
    )
    with zipfile.ZipFile(archive, "x", compression=zipfile.ZIP_DEFLATED) as z:
        for f in [*files, manifest]:
            z.write(f, f.relative_to(folder.parent))
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        assert all(
            z.read(f.relative_to(folder.parent).as_posix()) == f.read_bytes()
            for f in [*files, manifest]
        )
    stamp.write_text(
        f"{sha(archive)}  {archive.name}\n", encoding="ascii", newline="\n"
    )
    print(archive, sha(archive))


if __name__ == "__main__":
    pack(*map(Path, sys.argv[1:]))
