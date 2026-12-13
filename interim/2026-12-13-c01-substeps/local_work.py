"""Isolated observation of local contact work, using a verified four-stage prefix."""

import argparse
import hashlib
import io
import json
import os
import subprocess
import tarfile
from pathlib import Path

from native_opening import setup
from weighted_native import GROUND, HERE, MESH, ROOT, Fields, read, require, save, sha

REVISION = "15724032fb5529a251140e895c7eac3e345569e0"
LEVELS = (512, 1024, 256)
SOLVER = "target/release/examples/c01_methods" + (".exe" if os.name == "nt" else "")
KEYS = ("mean", "pressure", "margin", "turn", "defect", "slip", "work", "segments")


def sources():
    raw = subprocess.check_output(
        [
            "git",
            "-c",
            "core.autocrlf=false",
            "archive",
            "--format=tar",
            REVISION,
            "--",
            "Cargo.toml",
            "Cargo.lock",
            "src",
            "examples/c01_methods.rs",
            "examples/c01_methods",
        ],
        cwd=ROOT,
    )
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:") as tar:
        files = {f.name: tar.extractfile(f).read() for f in tar if f.isfile()}

    def edit(path, old, new):
        raw = files[path]
        require(raw.count(old.encode()) == 1, "changed observation site: " + old)
        files[path] = raw.replace(old.encode(), new.encode())

    point = "src/joint_law.rs"
    driver = "examples/c01_methods.rs"
    edit(
        point,
        "    pub status: Status,",
        "    #[serde(skip)]\n    pub local_work: [f64; 8],\n    pub status: Status,",
    )
    edit(
        point,
        "            status: Status::Stick,",
        "            local_work: [0.; 8],\n            status: Status::Stick,",
    )
    anchor = "        s.plastic_dissipation_kpa_m += dissipation;"
    edit(
        point,
        anchor,
        (HERE / "local_work.rs.inc").read_text(encoding="utf8").rstrip()
        + "\n"
        + anchor,
    )
    edit(
        driver,
        "impl Observer for Study {",
        """impl Observer for Study {
    fn stop_requested(&self) -> Result<bool> {
        Ok(std::path::Path::new("stop").exists())
    }""",
    )
    edit(
        driver,
        ".map(|q| q.plastic_dissipation_kpa_m)",
        ".map(|q| (q.plastic_dissipation_kpa_m, q.local_work))",
    )
    edit(
        driver,
        '["shear", "open", "recontact", "reverse", "reload", "return"]',
        '["shear", "open", "recontact"]',
    )
    return files


def check(root):
    expected = sources()
    actual = {
        p.relative_to(root).as_posix()
        for sub in ("src", "examples")
        for p in (root / sub).rglob("*")
        if p.is_file()
    }
    require(
        actual | {"Cargo.toml", "Cargo.lock"} == set(expected), "untracked probe code"
    )
    for name, raw in expected.items():
        require((root / name).read_bytes() == raw, "changed probe: " + name)
    return {
        "revision": REVISION,
        "files": {
            name: hashlib.sha256(raw).hexdigest() for name, raw in expected.items()
        },
        "solver": sha(root / SOLVER),
        "mesh": sha(MESH),
        "ground": sha(GROUND),
        "channels": list(KEYS),
    }


def build(root):
    require(not os.environ.get("CARGO_TARGET_DIR"), "use a private build")
    files = sources()
    root.mkdir()
    for name, raw in files.items():
        dest = root / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        with dest.open("xb") as f:
            f.write(raw)
    subprocess.run(
        [
            "cargo",
            "build",
            "--release",
            "--locked",
            "--offline",
            "--example",
            "c01_methods",
        ],
        cwd=root,
        check=True,
    )
    save(root / "build.json", check(root))


def config(n, control):
    data, _ = setup(n, control=control)
    require(
        [s["name"] for s in data["stages"]]
        == ["shear", "open", "recontact", "reverse", "reload", "return"],
        "wrong stage order",
    )
    data["stages"] = data["stages"][:3]
    del data["settings"]["boundary_refinements"]["reload"]
    return data


def run(root, control):
    before = check(root)
    require(before == read(root / "build.json"), "changed diagnostic")
    name = "control" if control else "weighted"
    for n in LEVELS:
        if (root / "stop").exists():
            break
        folder = root / name / str(n)
        folder.mkdir(parents=True)
        save(folder / "input.json", config(n, control))
        save(
            folder / "options.json",
            {
                "full_field_grid": 256,
                "dissipation_history": str(folder / "local.jsonl"),
            },
        )
        command = [
            root / SOLVER,
            MESH,
            GROUND,
            folder / "input.json",
            folder / "result.json",
            "--methods",
            folder / "options.json",
        ]
        print(name, n, "start", flush=True)
        with (
            Fields(folder / "fields", 256, "native") as fields,
            subprocess.Popen(command, cwd=root, stdout=subprocess.PIPE) as proc,
        ):
            for line in proc.stdout:
                fields.native(*json.loads(line))
            require(proc.wait() == 0, "failed probe")
        report = read(folder / "result.json")
        require(check(root) == before, "changed solver")
        print(name, n, report["complete"], report["stop"], flush=True)
        if not report["complete"]:
            break


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("mode", choices=("build", "control", "weighted"))
    args = cli.parse_args()
    root = args.root.resolve()
    require(
        root.is_relative_to((ROOT / "runs").resolve())
        and root != (ROOT / "runs").resolve(),
        "use a new folder under runs",
    )
    if args.mode == "build":
        build(root)
    else:
        run(root, args.mode == "control")
