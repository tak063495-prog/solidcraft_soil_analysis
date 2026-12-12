"""Generate two new loading histories with the original C-01 contact tolerances."""

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MESH = ROOT / "examples/joint-water-column-tet10-mesh.json"
GROUND = ROOT / "examples/ground-joint-water-mc.json"
P7 = HERE.with_name("2026-11-26-remaining-p7") / "c01/original1024/input.json"
P21 = HERE.with_name("2026-11-29-remaining-p21")
sys.path.insert(0, str(P21))
from tangent import prepare

BASE = 1 / 1024
# Preset before either trajectory. Each tuple specifies top displacement
# per unit factor in m and the factor at the end of the second stage.
ROUTES = {
    "oblique": (0.018, 0.014, 0.012, 0.04),
    "opening": (-0.014, 0.021, 0.012, 0.10),
}
START = -0.1


def require(v, message):
    if not v:
        raise ValueError(message)


def load(path):
    return json.loads(path.read_bytes())


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write(path, value):
    with path.open("x", encoding="utf-8", newline="\n") as f:
        print(json.dumps(value, indent=2, allow_nan=False), file=f)


def make(name):
    x, y, z, end = ROUTES[name]
    case = load(P7)
    settings = case["settings"]
    require(
        settings["initial_increment"] == BASE
        and settings["minimum_increment"] == BASE / 65536,
        "changed time scale",
    )
    settings["initial_increment"] = 1 / 16
    case["stages"] = [
        {
            "kind": "boundary",
            "name": "prime",
            "target_factor": START,
            "initial_increment": 1 / 16,
        },
        {
            "kind": "boundary",
            "name": "probe",
            "target_factor": end,
            "initial_increment": BASE,
        },
    ]
    controls = case["joint_system"]["global_step_control"]["path_error"]
    require(
        controls["slip_scale_m"] == 1e-4
        and controls["dissipation_scale_kpa_m"] == 1e-2,
        "changed error budgets",
    )
    mesh = load(MESH)
    lift = np.zeros_like(mesh["nodes"], dtype=float)
    for bc in case["boundary"]["constraints"]:
        require(not any(bc["gradient"]), "gradient")
        d = np.array(bc["direction"])
        if bc["node_set"] == "top":
            bc["value_m"] = float(d @ [x, y, z])
            lift[mesh["node_sets"]["top"]] += (end - START) * bc["value_m"] * d
        else:
            require(bc["node_set"] == "bottom" and not bc["value_m"], "fixed base")
    return case, lift.ravel()


def setup(work):
    work.mkdir(parents=True, exist_ok=False)
    prepare(work / "operators.npz")
    with np.load(work / "operators.npz", allow_pickle=False) as op:
        files = {}
        for route in ROUTES:
            folder = work / route
            folder.mkdir()
            case, lift = make(route)
            require(not np.any(op["P"] @ lift), "lift not prescribed")
            write(folder / "case.json", case)
            write(
                folder / "system.json",
                {
                    "stiffness": op["K"].tolist(),
                    "free_rows": op["P"].tolist(),
                    "lift": lift.tolist(),
                    "base": BASE,
                },
            )
            files[route] = {p: sha(folder / p) for p in ("case.json", "system.json")}
        write(
            work / "manifest.json",
            {
                "files": files,
                "mesh": sha(MESH),
                "ground": sha(GROUND),
                "source": sha(P7),
            },
        )


def solve(work, observer, name):
    where = work / name
    manifest = load(work / "manifest.json")
    require(
        sha(MESH) == manifest["mesh"]
        and sha(GROUND) == manifest["ground"]
        and sha(P7) == manifest["source"],
        "changed source",
    )
    require(
        all(sha(where / p) == h for p, h in manifest["files"][name].items()),
        "changed case",
    )
    require(load(where / "case.json") == make(name)[0], "different trajectory")
    print(name, sha(observer), flush=True)
    subprocess.run(
        [
            observer,
            MESH,
            GROUND,
            where / "case.json",
            where / "system.json",
            where / "run",
        ],
        check=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--observer", type=Path)
    parser.add_argument("--route", choices=ROUTES)
    args = parser.parse_args()
    if args.route and args.observer:
        solve(args.folder.resolve(), args.observer.resolve(), args.route)
    elif args.route or args.observer:
        parser.error("--route and --observer go together")
    else:
        setup(args.folder.resolve())
