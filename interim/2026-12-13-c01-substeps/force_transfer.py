"""Explain recontact force differences at the same displacement in the elastic C-01 columns."""

import argparse
import json
from pathlib import Path

import numpy as np
from assess import Fields
from reaction import GRID, START, STOP, phases
from route_report import (
    HASHES,
    HERE,
    LEVELS,
    MESH,
    PATHS,
    bundle,
    read,
    replay,
    require,
    sha,
    source,
)
from uniform import GROUND

RESULT = HERE / "force-transfer.json"
STRESS_TOL = 1e-8
FORCE_TOL = 1e-9
MESH_SHA = "76c1586e1529c116a5f09e15171772490d34ff918d76ef7b4f31fdd878d3a8c3"
GROUND_SHA = "bb3ffbba96527fb0edbb9a21dc6951fb779866ec08ceeb19889d9c333e47abef"


def reaction_map(k, c, kn, kt, weight, closed, top, free):
    """Adjoint of the fixed-contact elasticity equations for top force Y."""
    terms = np.column_stack([kt, kt, kn]) * weight[:, None] * closed[:, None]
    matrix = k + (c * terms[:, :, None]).reshape(-1, len(k)).T @ c.reshape(-1, len(k))
    v = np.zeros(len(k))
    v[top] = 1
    v[free] = np.linalg.solve(matrix[np.ix_(free, free)].T, -(v @ matrix[:, free]))
    require(np.max(abs(v @ matrix[:, free])) < 1e-8, "adjoint residual")
    return -(c @ v)[:, :2] * terms[:, :2], -v[free]


def anchor(jump, traction, slip, closed, kt, kn):
    """Use the first closed sample of each point, then hold its reference fixed."""
    require(
        np.all(closed[-1]) and not np.any(closed[:-1] & ~closed[1:]),
        "nonmonotone closure",
    )
    require(
        np.isfinite(jump).all()
        and np.isfinite(traction).all()
        and np.isfinite(slip).all(),
        "invalid contact data",
    )
    first = np.argmax(closed, axis=0)
    ids = np.arange(len(first))
    increase = slip[:, 1:, :, :2] - slip[:, :1, :, :2]
    require(not increase[:, ~closed].any(), "slip while open")
    at = (
        jump[:, first, ids, :2]
        - increase[:, first, ids]
        - traction[:, first, ids, :2] / kt[None, :, None]
    )
    approx = np.zeros_like(traction)
    approx[:, :, :, :2] = (jump[:, :, :, :2] - at[:, None] - increase) * kt[
        None, None, :, None
    ]
    approx[:, :, :, 2] = kn * jump[:, :, :, 2]
    approx[:, ~closed] = 0
    error = float(np.max(abs(approx - traction)))
    require(error <= STRESS_TOL, "different reclosure reference")
    return at, increase, error


def fields(work, route, report, inputs):
    return read_fields([source(work, route, n) for n in LEVELS], route, report, inputs)


def read_fields(places, route, report, inputs):
    data = []
    for n, place in zip(LEVELS, places, strict=True):
        entry = report["levels"][str(n)]
        raw = (place / "input.json").read_bytes()
        require(
            sha(place / "input.json") == entry["input_sha256"]
            and raw == inputs[f"{route}-n{n}.json"],
            "different loading",
        )
        h = replay(place, entry)
        for key in (
            "plastic_strain",
            "material_return",
            "equivalent_plastic_strain",
            "plastic_work",
        ):
            require(not h.grid(key, GRID)[START:STOP].any(), "inelastic body")
        d = {
            key: h.grid(key, GRID)[START - 1 : STOP].copy()
            for key in (
                "jump",
                "traction",
                "plastic_slip",
                "reaction",
                "contact_status",
                "u",
            )
        }
        data.append(d)
    return {key: np.stack([x[key] for x in data]) for key in data[0]}


def response(data, op, mesh):
    split = phases(data["contact_status"])
    closed = data["contact_status"][0, 1:] != 0
    top, bottom = [np.array(mesh["node_sets"][k]) for k in ("top", "bottom")]
    fixed = np.r_[top, bottom]
    free = np.setdiff1d(np.arange(162), (3 * fixed[:, None] + np.arange(3)).ravel())
    require(
        not np.diff(data["u"][:, 1:, fixed], axis=0).any(),
        "different support displacement",
    )
    s = op.system
    require(
        np.all(s.normal == [0, 0, 1]) and len(s.weight) == 32 and (s.weight > 0).all(),
        "unexpected contact",
    )
    jump = data["jump"][:, 1:]
    require(
        np.max(
            abs(
                np.einsum("qcd,ltd->ltqc", s.c, data["u"][:, 1:].reshape(3, GRID, 162))
                - jump
            )
        )
        < 1e-12,
        "jump mismatch",
    )
    at, inc, stress_error = anchor(
        jump, data["traction"][:, 1:], data["plastic_slip"], closed, s.kt, s.kn
    )
    first = closed.argmax(axis=0)
    modes, select = np.unique(closed, axis=0, return_inverse=True)
    lookup = [
        reaction_map(op.k, s.c, s.kn, s.kt, s.weight, mask, 3 * top + 1, free)
        for mask in modes
    ]
    maps = np.stack([v for v, _ in lookup])[select.ravel()]
    adj = np.stack([v for _, v in lookup])[select.ravel()]
    delta = -np.diff(data["reaction"][:, 1:], axis=0)
    force = delta[:, :, top, 1].sum(axis=-1)
    residual = np.einsum("tf,ltf->lt", adj, delta.reshape(2, GRID, -1)[:, :, free])
    ref = maps[None] * (-np.diff(at, axis=0))[:, None]
    motion = maps[None] * (-np.diff(inc, axis=0))
    require(
        not ref[:, ~closed].any() and not motion[:, ~closed].any(), "open contribution"
    )
    rebuilt = residual + (ref + motion).sum(axis=(-2, -1))
    err = float(np.max(abs(rebuilt - force)))
    require(err <= FORCE_TOL, "unexplained top force: " + str(err))
    return {
        "split": split,
        "first": first,
        "at": at,
        "inc": inc,
        "maps": maps,
        "force": force,
        "ref": ref,
        "motion": motion,
        "residual": residual,
        "max_stress_kpa": stress_error,
        "max_force_kn": err,
    }


def contribution(delta, y):
    require(delta.shape == y.shape, "different load grid")
    share = (delta * y).sum(axis=1)
    return {
        "norm_kn": np.linalg.norm(delta, axis=1).tolist(),
        "dot_kn2": share.tolist(),
        "margin_kn2": float(share[0] - share[1]),
    }


def summarize(resp, prior):
    y = resp["force"]
    require(
        np.allclose(
            np.linalg.norm(y, axis=1),
            [prior[k + "_norm"] for k in ("coarse", "fine")],
            rtol=1e-12,
            atol=0,
        ),
        "saved force norm differs",
    )

    def item(t):
        a = t.sum(axis=-1)
        return contribution(a, y)

    def group(mask):
        a, b = [resp[k][:, :, mask].sum(axis=2) for k in ("ref", "motion")]
        return {
            "total": item(a + b),
            "anchor": item(a),
            "slip": item(b),
            "x": contribution((a + b)[:, :, 0], y),
            "y": contribution((a + b)[:, :, 1], y),
        }

    groups = {int(i) + 1: group(resp["first"] == i) for i in np.unique(resp["first"])}
    cells = [group(np.array([i])) for i in range(32)]
    residual = contribution(resp["residual"], y)
    target = contribution(y, y)
    for parts in (groups.values(), cells):
        total = np.array(residual["dot_kn2"]) + np.array(
            [g["total"]["dot_kn2"] for g in parts]
        ).sum(axis=0)
        require(
            np.allclose(total, target["dot_kn2"], rtol=1e-6, atol=1e-20),
            "unexplained force energy",
        )
    return {
        "first_closed": (resp["first"] + 1).tolist(),
        "split": resp["split"],
        "max_stress_kpa": resp["max_stress_kpa"],
        "max_force_kn": resp["max_force_kn"],
        "combined": target,
        "free_residual": residual,
        "all_points": group(np.arange(32)),
        "by_first_closed": {str(k): v for k, v in groups.items()},
        "points": cells,
    }


def compute(work):
    require(sha(MESH) == MESH_SHA and sha(GROUND) == GROUND_SHA, "different fixture")
    inputs = bundle()
    mesh = read(MESH)
    modes = HERE / "reaction-modes.json"
    prior = read(modes)
    require(prior["reports_sha256"] == HASHES, "different reaction sources")
    model = Fields(work, GRID, "native").study.prior
    case = json.loads(inputs["original-n256.json"])
    op = model.operators(mesh, read(GROUND), case, "cut")
    results = {}
    for route, (name, _) in PATHS.items():
        report = HERE / name
        require(sha(report) == HASHES[route], "different source")
        current = json.loads(inputs[f"{route}-n256.json"])
        require(
            current["boundary"] == case["boundary"]
            and current["joint_system"] == case["joint_system"],
            "different constants",
        )
        data = fields(work, route, read(report), inputs)
        if route == "original":
            shared = data
        if route == "alternate":
            require(
                all(np.array_equal(data[k], shared[k]) for k in data),
                "different common path",
            )
        resp = response(data, op, mesh)
        results[route] = (
            op,
            resp,
            summarize(resp, prior["routes"][route]["top_axis"]["y"]),
        )
    return results


def report(work):
    return {
        "modes_sha256": sha(HERE / "reaction-modes.json"),
        "force_limit_kn": FORCE_TOL,
        "stress_limit_kpa": STRESS_TOL,
        "routes": {k: row for k, (_, _, row) in compute(work).items()},
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = report(args.work)
    if args.check:
        require(result == read(RESULT), "different results")
    else:
        with RESULT.open("x", encoding="utf8", newline="\n") as f:
            print(json.dumps(result, indent=2, allow_nan=False), file=f)
