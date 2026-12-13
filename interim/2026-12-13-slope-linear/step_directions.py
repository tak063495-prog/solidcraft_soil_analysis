"""Map the saved 1501-step correction candidates onto nodes of the slope."""

import argparse
import json
import subprocess
from pathlib import Path

import late_switch
import numpy as np
from compare import load, require
from experiment import HERE, replay
from late_linear import assess, read_system
from late_switch_audit import TARGET
from recheck_audit import write

LAYOUT = "060b30b13877177dbca0955682b6229635775c08fe909424469019f403a96013"
TRIALS = ("column-evidence", "partition-limited", "partition-shorter")


def compile_map(original, job, folder):
    folder.mkdir()
    deps = original / "target/release/deps"
    options = []
    for lib in ("soil_fem_3d", "serde_json"):
        (path,) = deps.glob(f"lib{lib}-*.rlib")
        options.extend(["--extern", f"{lib}={path}"])
    exe = folder / "map_corrections.exe"
    subprocess.run(
        [
            "rustc",
            "--edition=2024",
            "-O",
            HERE / "map_corrections.rs",
            "-L",
            f"dependency={deps}",
            *options,
            "-o",
            exe,
        ],
        check=True,
    )
    subprocess.run([exe, job / "inputs", folder / "coordinates.json"], check=True)


def mapping(folder, mesh):
    path = folder / "coordinates.json"
    require(replay.sha(path) == LAYOUT, "different nodal map")
    t = np.array(load(path))
    index = t[:, :2].astype(int)
    pairs = {(int(i), int(j)) for i, j in index}
    expected = {
        (i, j)
        for j, k in ((0, "fixed_x"), (2, "fixed_z"))
        for i in set(range(9963)) - set(mesh["node_sets"][k])
    }
    require(
        t.shape == (19320, 3)
        and np.all(t[:, 2] == 1.0)
        and pairs == expected
        and len(pairs) == len(t),
        "incorrect free coordinates",
    )
    return index.T


def measure(u, x, b, ref):
    scale = float(np.linalg.norm(x))
    require(
        scale > 0
        and np.isfinite(u).all()
        and np.isclose(scale, np.linalg.norm(u), rtol=1e-13, atol=0),
        "invalid correction",
    )
    z = np.linalg.norm(u, axis=1)
    peak = int(z.argmax())
    ranked = np.sort(z**2)[::-1]
    return {
        "norm_m": scale,
        "max_node": peak,
        "max_norm_m": float(z[peak]),
        "peak_vector_m": u[peak].tolist(),
        "nodes_for_90pct_squared": int(
            np.searchsorted(np.cumsum(ranked), 0.9 * scale**2) + 1
        ),
        "rhs_norm_kn": float(np.linalg.norm(b)),
        "load_per_correction_kn_m": float(np.linalg.norm(b) / scale),
        "cosine_to_first": float((x / scale) @ ref),
    }


def collect(job, folders, work):
    late_switch.validate(job)
    mesh = load(job / "inputs/mesh.json")
    ids, axis = mapping(work, mesh)
    coordinates = np.asarray(mesh["nodes"])
    require(
        coordinates.shape == (9963, 3) and np.isfinite(coordinates).all(),
        "unexpected nodes",
    )
    plane = np.flatnonzero(coordinates[:, 1] == 0.5)
    require(len(plane) == 3321, "missing mid section")
    rows = []
    directions = []
    plots = []
    for trial, folder in zip(TRIALS, folders, strict=True):
        data = load(HERE / trial / "summary.json")
        require(data["input"] == late_switch.FAILED, "different stopped job")
        for p in data["interventions"]:
            if p["target"] != TARGET:
                continue
            index = p["solve"]
            matrix = folder / f"probe-{index}-system.bin"
            require(
                replay.sha(matrix) == p["matrix_rhs_sha256"], "changed linear system"
            )
            a, b = read_system(matrix.read_bytes())
            x = np.fromfile(folder / f"probe-{index}-final.bin", dtype="<f8")
            actual, _ = assess(a, b, x)
            require(actual == p["final"], "different candidate or exact residual")
            u = np.zeros_like(coordinates, dtype=float)
            u[ids, axis] = x
            directions.append(x / np.linalg.norm(x))
            info = measure(u, x, b, directions[0])
            peak = info["max_node"]
            entry = {
                "trial": trial,
                "solve": index,
                "used": p["used"],
                "sha256": actual["solution_sha256"],
                "peak_position_m": coordinates[peak].tolist(),
                **info,
            }
            rows.append(entry)
            if index == 43 or not p["used"]:
                plots.append({"key": len(rows) - 1, "u": u[plane][:, [0, 2]].tolist()})
    require(
        [r["solve"] for r in rows] == [43, 44, 45, 46, 47, 48, 10, 7]
        and len(plots) == 4,
        "wrong saved candidate set",
    )
    cosines = np.stack(directions) @ np.stack(directions).T
    result = {
        "layout": LAYOUT,
        "rows": rows,
        "cosines": cosines.tolist(),
        "min_abs_cosine": float(abs(cosines).min()),
    }
    payload = {
        "nodes": np.column_stack((plane, coordinates[plane][:, [0, 2]])).tolist(),
        "frames": plots,
        "rows": rows,
    }
    return result, payload


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("job", "original", "limited", "shorter", "work", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--check", action="store_true")
    cli.add_argument(
        "--map", action="store_true", help="build a new lookup in an unused work folder"
    )
    args = cli.parse_args()
    inputs = [args.original, args.limited, args.shorter]
    if args.map:
        late_switch.validate(args.job)
        compile_map(args.original, args.job, args.work)
    result, view = collect(args.job, inputs, args.work)
    if not args.check:
        args.output.mkdir()
    write(
        args.output / "directions.json",
        (json.dumps(result, indent=2, allow_nan=False) + "\n").encode(),
        args.check,
    )
    write(
        args.output / "surface.json.gz",
        json.dumps(view, allow_nan=False, separators=(",", ":")).encode(),
        args.check,
    )
    print(result["min_abs_cosine"])
    for r in result["rows"]:
        print(
            r["trial"],
            r["solve"],
            r["max_node"],
            r["norm_m"],
            r["load_per_correction_kn_m"],
            r["cosine_to_first"],
        )
