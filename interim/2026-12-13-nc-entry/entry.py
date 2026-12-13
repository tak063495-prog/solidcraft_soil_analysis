"""Bind a selected P20 predictor to a complete parent before a material call."""

import argparse
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
INTERIM = HERE.parent
P19 = INTERIM / "2026-11-28-remaining-p19/nc"
P20 = INTERIM / "2026-11-28-remaining-p20/nc"
P23 = INTERIM / "2026-11-29-remaining-p23/nc"
ORIGIN = INTERIM / "2026-11-23-nc01-coordinate-polish"
MAP = INTERIM / "2026-11-25-remaining5-p1/nc/increment-4.npz"
sys.path.insert(0, str(INTERIM.parent / "tools"))
from verify_high_order import physical, prepare

PINS = {
    P20
    / "global.jsonl": "02dc1867919aa75e80ed8d702e1cbde95552bf8562cf1023513395b476f2d27b",
    P20
    / "point351.jsonl.gz": "0ec41dbaa34f88d9173903276c727dd6626b5d9dccf189403bfa4e41beecb39d",
    MAP: "56afc70572dd7423953c27a638637f764051029ca6ea81a9def2aefa602bf0e0",
    ORIGIN
    / "measurements.json": "a26a92afff06fbf073f7b910398405df65af63cbdc0f106be2447743f98b5014",
    P23
    / "recovery.json": "02b63896f37337b3f373318629530ae6702f1c390f53afeec24d66c661608859",
}
COMPONENTS = ["xx", "yy", "zz", "xy", "yz", "zx"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def encode(value):
    return json.dumps(value, allow_nan=False, separators=(",", ":")).encode()


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def pinned(file):
    data = file.read_bytes()
    require(sha(data) == PINS[file], "source changed: " + file.name)
    return data


def records():
    rows = list(map(json.loads, pinned(P20 / "global.jsonl").splitlines()))
    require(len(rows) == 2 * (2000 - 1406), "incomplete ledger")
    return {a["total"]: (a, b) for a, b in zip(rows[::2], rows[1::2], strict=True)}


def parent_hash(parent):
    return sha(
        encode(
            [
                parent[k]
                for k in ("active_material_states", "load", "secant", "displacement_m")
            ]
        )
    )


def bind(start, parent):
    digest = parent_hash(parent)
    require(digest == parent["state_hash"] == start["parent_hash"], "different parent")
    require(
        parent["load"] == start["lambda_before"]
        and len(parent["active_material_states"]) == 48 * 27
        and len(parent["secant"]) == 349
        and parent["secant"][-1] == start["predictor_secant_lambda"],
        "invalid parent state",
    )
    return digest


def geometry(inputs):
    """Use the archived free-DOF order and the original active-element layout."""
    meta = json.loads(pinned(ORIGIN / "measurements.json"))
    for name, digest in meta["input_sha256"].items():
        require(sha((inputs / name).read_bytes()) == digest, "wrong NC inputs")
    with ZipFile(ORIGIN / "evidence.zip") as z:
        raw = z.read("run.json")
    require(sha(raw) == meta["run_sha256"], "different section")
    run = json.loads(raw)
    case = run["case"]["settings"]
    require(
        case["material_maximum_substep"] == 0.001
        and case["mcc_integration"] == "midpoint",
        "unsupported integration",
    )
    mesh = json.loads((inputs / "mesh.json").read_bytes())
    quads, offsets = prepare(mesh, run["integration_points"])
    state = run["last_committed"]
    live = np.flatnonzero(state["active_elements"])
    from io import BytesIO

    with np.load(BytesIO(pinned(MAP)), allow_pickle=False) as f:
        free = f["free"].copy()
    nodes = np.unique(np.array(mesh["tetrahedra10"])[live])
    expected = (
        3 * np.setdiff1d(nodes, mesh["node_sets"]["bottom"])[:, None] + np.arange(3)
    ).ravel()
    require(
        len(live) == 48
        and np.array_equal(np.sort(free), expected)
        and len(free) == 348
        and len(mesh["nodes"]) == 250
        and np.all(np.diff(offsets) == 27),
        "unexpected layout",
    )
    laws = {
        m["id"]: dict(m["mcc"], integration=case["mcc_integration"])
        for m in run["ground"]["materials"]
    }
    # Reuse the original excavation load path for predictor-force diagnostics.
    mask = np.array(state["active_elements"])
    require(
        run["ground"]["initialization"]["water_level_m"] is None,
        "expected dry excavation",
    )
    base = physical(
        mesh,
        run["ground"],
        mask,
        state["surface_pressure_kpa"],
        run["case"]["pressure_on_original_surface_only"],
    )[0].ravel()
    hold = np.array(run["excavation_audits"][0]["initial_holding_load_kn"])
    np.testing.assert_allclose(
        base + (1 - state["stage_progress"]) * hold,
        state["applied_nodal_load_kn"],
        atol=3e-12,
        rtol=0,
    )
    return {
        "free": free,
        "base": base,
        "hold": hold,
        "weights": np.array([quads[e]["weight"] for e in live]),
        "live": live,
        "offsets": offsets,
        "materials": state["element_material_ids"],
        "laws": laws,
        "b": np.array([quads[e]["b"] for e in live]),
        "dofs": np.array(
            [(3 * quads[e]["nodes"][:, None] + np.arange(3)).ravel() for e in live]
        ),
    }


def predictor(geom, parent, width):
    # The corrector scales the secant before B is applied. Forming B*t first
    # reproduces the point-351 selector, not the actual material argument.
    dz = width * np.asarray(parent["secant"], dtype=np.float64)
    u = np.zeros(750)
    u[geom["free"]] = dz[:-1]
    strains = -np.einsum("eqai,ei->eqa", geom["b"], u[geom["dofs"]]).reshape(-1, 6)
    require(
        strains.shape == (1296, 6) and np.isfinite(strains).all(),
        "invalid section increment",
    )
    needed = np.maximum(1, np.ceil(np.abs(strains).sum(axis=1) / 0.001)).astype(int)
    require(needed.max() <= 50_000, "outside material partition limit")
    return strains, np.where(needed > 1, 2 * needed, 1)


def normalize(state):
    # Retain the power of two separately. Do not convert to physical binary64 kPa.
    normalized = state.copy()
    exp = normalized.pop("stress_exponent")
    pc = normalized["preconsolidation_pressure_kpa"]
    require(
        type(exp) is int and math.isfinite(pc) and pc > 0, "invalid homogeneous state"
    )
    shift = -math.floor(math.log2(pc))
    normalized["preconsolidation_pressure_kpa"] = math.ldexp(pc, shift)
    stress = "effective_stress_compression_positive_kpa"
    normalized[stress] = [math.ldexp(v, shift) for v in normalized[stress]]
    return normalized, exp - shift


def capture(geom, parent, start, verdict, point):
    return capture_rows(geom, parent, start, verdict, [point])[0]


def capture_rows(geom, parent, start, verdict, points):
    require(
        start["event"] == "start"
        and verdict["event"] == "verdict"
        and start["path"] == verdict["path"]
        and start["total"] == verdict["total"],
        "mispaired trial",
    )
    strain, counts = predictor(geom, parent, start["width_m"])
    require(
        verdict["iterations"][0] == {"repartition": int(counts.max())}
        and counts.max() == 4,
        "different predictor partition",
    )
    return predictor_rows(geom, parent, start, points, strain, counts)


def check_points(points):
    require(
        points
        and all(type(p) is int and 0 <= p < 48 * 27 for p in points)
        and len(points) == len(set(points)),
        "invalid selection",
    )


def predictor_rows(geom, parent, start, points, strain, counts):
    """Hash the complete parent once, preserving the requested active-point order."""
    check_points(points)
    digest = bind(start, parent)
    return [
        _row(geom, parent, start, point, strain, counts, digest) for point in points
    ]


def _row(geom, parent, start, point, strain, counts, digest):
    slot, local = divmod(point, 27)
    element = int(geom["live"][slot])
    material = geom["materials"][element]
    state = parent["active_material_states"][point]
    normalized, exponent = normalize(state)
    request = {
        "point": point,
        "id": f"p20/{start['path']}/{start['total']}/{point}/{digest}",
        "law": geom["laws"][material],
        "state": normalized,
        "strain": strain[point].tolist(),
        "count": int(counts[point]),
    }
    return {
        "trial": start["total"],
        "series": start["path"],
        "width_m": start["width_m"],
        "load": parent["load"],
        "parent_sha256": digest,
        "global_iteration_zero_based": int(counts.max() > 1),
        "kind": "predictor_after_repartition" if counts.max() > 1 else "predictor",
        "perturbation": None,
        "material": material,
        "active_element": slot,
        "mesh_element": element,
        "quadrature_point": local,
        "mesh_point": int(geom["offsets"][element]) + local,
        "layout": [48, 27, 6],
        "engineering_strain_compression_positive": COMPONENTS,
        "parent_state": state,
        "physical_stress_exponent": exponent,
        "request": request,
        "input_sha256": sha(encode(request)),
    }


def target_ids(ledger):
    wanted = json.loads(pinned(P23 / "recovery.json"))["stops"]
    ids = []
    for row in wanted:
        t = row["trial"]
        start, verdict = ledger[t]
        require(
            start["path"] == row["series"]
            and start["parent_hash"] == row["parent_hash"] == verdict["end_hash"]
            and verdict["accepted"] is False
            and verdict["iterations"] == [{"repartition": 4}]
            and "active point 272, tangent" in verdict["reason"]
            and "midpoint local line search failed" in verdict["reason"],
            "changed stopping point",
        )
        ids.append(t)
    require(len(set(ids)) == len(ids) == 10, "unverified stop list")
    return sorted(ids)


def load_parent(path):
    with gzip.open(path, "rt", encoding="utf8") as f:
        return json.load(f)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("inputs", type=Path)
    cli.add_argument("parent", type=Path, help="complete frozen JSON.gz parent")
    cli.add_argument("trial", type=int)
    cli.add_argument("output", type=Path)
    cli.add_argument("--points", type=int, nargs="+", default=[272])
    args = cli.parse_args()
    ledger = records()
    require(args.trial in target_ids(ledger), "not a recorded rejection")
    data = capture_rows(
        geometry(args.inputs),
        load_parent(args.parent),
        *ledger[args.trial],
        args.points,
    )
    with args.output.open("xb") as stream:
        for row in data:
            stream.write(encode(row) + b"\n")
