"""Compare every continuous component and discrete label of two matching endpoints."""

import math
from collections import Counter

import numpy as np
from compare import load, require
from experiment import replay

NODES = 9963
CELLS = 4800
POINTS = CELLS * 27
END = 0.4833984375
GLOBAL = {
    "displacement_m": (NODES, 3),
    "applied_nodal_load_kn": (3 * NODES,),
    "excavation_release_load_kn": (3 * NODES,),
    "geostatic_release_load_kn": (3 * NODES,),
}
MATERIAL = {
    "effective_stress_compression_positive_kpa": (POINTS, 6),
    "plastic_strain_compression_positive": (POINTS, 6),
    "equivalent_plastic_strain": (POINTS,),
    "plastic_work_kpa": (POINTS,),
    "void_ratio": (POINTS,),
}
RETURNS = {
    "elastic",
    "shear_face",
    "compression_edge",
    "extension_edge",
    "shear_apex",
    "tension_face",
    "tension_edge",
    "tension_apex",
    "mixed",
}


def numeric(a, b, shape):
    a, b = np.asarray(a), np.asarray(b)
    require(
        a.shape == b.shape == shape
        and a.dtype.kind in "fiu"
        and b.dtype.kind in "fiu"
        and np.isfinite(a).all()
        and np.isfinite(b).all(),
        "wrong field shape or value",
    )
    a, b = a.astype(float, copy=False), b.astype(float, copy=False)
    delta = np.abs(b - a)
    norm = float(np.linalg.norm(a))
    error = float(np.linalg.norm(delta))
    require(math.isfinite(norm) and math.isfinite(error), "field overflow")
    index = np.unravel_index(delta.argmax(), shape)
    return {
        "components": int(a.size),
        "reference_norm": norm,
        "difference_norm": error,
        "relative_norm": error / norm if norm else None,
        "max_absolute": float(delta[index]),
        "max_index": list(map(int, index)) if delta[index] else None,
        "at_maximum": [float(a[index]), float(b[index])] if delta[index] else None,
    }


def categorical(a, b):
    require(len(a) == len(b) > 0 and set(a + b) <= RETURNS, "invalid return labels")
    indices = [
        i for i, (left, right) in enumerate(zip(a, b, strict=True)) if left != right
    ]
    return {
        "count": len(a),
        "mismatches": len(indices),
        "first_index": indices[0] if indices else None,
        "changes": dict(Counter(a[i] + " -> " + b[i] for i in indices)),
        "control": dict(Counter(a)),
        "candidate": dict(Counter(b)),
    }


def state(path, digest, *, end=END):
    require(replay.sha(path) == digest, "different field file")
    return validate_state(load(path), end=end)


def validate_state(data, *, end):
    require(
        set(data)
        == set(GLOBAL)
        | {
            "active_elements",
            "surface_pressure_kpa",
            "boundary_factor",
            "stage_index",
            "stage_progress",
            "material_states",
        },
        "unaccounted field",
    )
    require(
        data["stage_index"] == 0
        and data["stage_progress"] == end
        and data["surface_pressure_kpa"] == data["boundary_factor"] == 0,
        "different load",
    )
    require(
        len(data["active_elements"]) == CELLS
        and all(v is True for v in data["active_elements"]),
        "different active set",
    )
    rows = data["material_states"]
    names = set(MATERIAL) | {"last_return"}
    require(
        len(rows) == POINTS and all(r.keys() == names for r in rows),
        "invalid material point layout",
    )
    return data


def fields(folder, outcome, *, end=END):
    require(outcome["matched"] and outcome["progress"] == end, "different endpoint")
    a = state(folder / "control-fields.json", outcome["control"], end=end)
    b = state(folder / "candidate-fields.json", outcome["state"], end=end)
    return compare_states(a, b)


def compare_states(a, b):
    result = {name: numeric(a[name], b[name], shape) for name, shape in GLOBAL.items()}
    left, right = a["material_states"], b["material_states"]
    for name, shape in MATERIAL.items():
        result[name] = numeric([r[name] for r in left], [r[name] for r in right], shape)
    returns = categorical(
        [r["last_return"] for r in left], [r["last_return"] for r in right]
    )
    return {
        "nodes": NODES,
        "active_elements": CELLS,
        "points": POINTS,
        "fields": result,
        "last_return": returns,
    }
