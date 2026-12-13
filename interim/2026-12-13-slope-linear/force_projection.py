"""Measure actual residuals near a failed Newton correction, without advancing a stage."""

import argparse
import shutil
from pathlib import Path

import late_switch
import numpy as np
import partition_limit
import secant_weight
import wider
from column_probe import inject
from compare import load, require
from experiment import HERE, ROOT, frozen, replay
from late_linear import read_system
from retain import execute
from soft_direction import iterate, unit

MODE = "force_projection"
REFERENCE = HERE / "partition-weighted"


def basis(weighted):
    report = load(REFERENCE / "summary.json")
    entry = report["interventions"][-1]
    system = weighted / "probe-7-system.bin"
    vector = weighted / "probe-7-final.bin"
    require(
        report["input"] == late_switch.FAILED
        and entry["solve"] == 7
        and not entry["used"]
        and replay.sha(system) == entry["matrix_rhs_sha256"]
        and replay.sha(vector) == entry["final"]["solution_sha256"],
        "expected frozen seventh system",
    )
    a, b = read_system(system.read_bytes())
    x = np.fromfile(vector, dtype="<f8")
    history, v, u = iterate(a, x, unit(x))
    pair = history[-1]
    require(
        max(pair["right_relative"], pair["left_relative"]) < 1e-5
        and 0.99999 < pair["candidate_cosine"] < 1,
        "unresolved pair",
    )
    return a, b, x, v, u, pair


def inputs(weighted):
    _, b, x, v, _, _ = basis(weighted)
    return {"load.bin": b, "direction.bin": x, "along.bin": v * (v @ x)}


def code():
    files = secant_weight.code()
    path = "src/stages/trial.rs"
    files[path] = inject(files[path].decode(), secant_weight.MODE, MODE).encode()
    path = "src/stages.rs"
    site = "            let gauges = if let Some(geometry) = &rigid_geometry {"
    files[path] = inject(
        files[path].decode(),
        site,
        (HERE / "force_projection.rs.inc").read_text(encoding="utf8") + "\n" + site,
    ).encode()
    return files


def check(folder, vectors):
    build = partition_limit.check(folder, code)
    require(
        all(
            (folder / k).read_bytes() == v.astype("<f8").tobytes()
            for k, v in vectors.items()
        ),
        "changed basis",
    )
    build["vectors"] = {k: replay.sha(folder / k) for k in vectors}
    return build


def run(work, job, weighted):
    require(
        work.is_relative_to((ROOT / "runs").resolve())
        and not work.exists()
        and not work.is_relative_to(job)
        and not work.is_relative_to(weighted),
        "fresh folder outside source jobs",
    )
    late_switch.validate(job)
    files = code()
    vectors = inputs(weighted)
    frozen(work, wider.VERSION)
    for path, raw in files.items():
        (work / path).write_bytes(raw)
    for name, v in vectors.items():
        v.astype("<f8").tofile(work / name)
    for name in ("inputs/mesh.json", "incomplete.json"):
        shutil.copyfile(job / name, work / Path(name).name)
    execute(work, lambda folder: check(folder, vectors), (MODE,))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("work", "job", "weighted"):
        cli.add_argument(key, type=Path)
    args = cli.parse_args()
    run(args.work.resolve(), args.job.resolve(), args.weighted.resolve())
