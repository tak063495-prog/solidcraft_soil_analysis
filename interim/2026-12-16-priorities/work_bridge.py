"""Pass the plane virtual field to the project's 3D Tet10 work checker."""

import json
import math
import subprocess
import sys

import numpy as np
from limit_proof import check_velocity
from slope_limit import GEOMETRY, ROOT, TAN, grid

sys.path.insert(0, str(ROOT / "tools"))
from prepare_slope_h_series import slope_mesh


def read(file):
    return json.loads(file.read_bytes())


def run(exe, dest, proof):
    if not __debug__:
        raise RuntimeError("enable assertions")
    n = proof["n"]
    k = proof["factor_milli"]
    estimate = check_velocity(proof)
    F = k / 1000
    x, _, scale = grid(n)
    mesh, _ = slope_mesh(read(GEOMETRY), n, depth_divisions=2)
    data = ROOT / "interim/2026-12-15-paths"
    constraints = read(data / "griffiths-case.json")["boundary"]["constraints"]
    material = read(data / "griffiths-ground.json")["materials"][0]
    assert (
        material["unit_weight_kn_m3"] == 20
        and material["mohr_coulomb"]["dilation_deg"] == 0
    )
    mc = material["mohr_coulomb"]
    assert mc["flow"] == "non_associated" and mc["tension_cutoff_kpa"] is None
    assert math.isclose(mc["cohesion_kpa"], 10 / 1.35)
    assert math.isclose(math.tan(math.radians(mc["friction_deg"])), TAN / 1.35)
    assert constraints == [
        {"node_set": name, "direction": direction, "value_m": 0}
        for name, direction in (
            ("all", [0, 1, 0]),
            ("fixed_x", [1, 0, 0]),
            ("fixed_z", [0, 0, 1]),
        )
    ]
    mc.update(cohesion_kpa=10 / F, friction_deg=math.degrees(math.atan(TAN / F)))
    field = np.asarray(proof["velocity"], float) / proof["denominator"]
    xyz = np.asarray(mesh["nodes"])
    nodes = mesh["node_sets"]
    assert sorted(nodes["all"]) == list(range(len(xyz)))
    base = xyz[:, 2] == 0
    assert sorted(nodes["fixed_z"]) == np.flatnonzero(base).tolist()
    assert sorted(nodes["fixed_x"]) == np.flatnonzero(base | (xyz[:, 0] == 0)).tolist()
    assert set(mesh["material_ids"]) == {1}
    tets = np.asarray(mesh["tetrahedra10"])
    p = xyz[tets[:, :4]]
    vol = np.linalg.det(p[:, 1:] - p[:, :1]) / 6
    assert np.all(vol > 0) and abs(vol.sum() - 220) < 1e-9
    g = np.zeros_like(xyz)
    # Tet10 body integration, corner -V/20 and midside V/5.
    for a in range(10):
        np.add.at(g[:, 2], tets[:, a], vol if a < 4 else -4 * vol)
    np.testing.assert_allclose(g.sum(axis=0), [0, 0, -4400], rtol=0, atol=1e-8)
    lookup = {tuple(row): val for row, val in zip(x.tolist(), field, strict=True)}
    u = np.zeros_like(xyz)
    ids = np.unique(tets[:, :4])
    keys = np.rint(xyz[ids][:, [0, 2]] * scale).astype(int)
    np.testing.assert_allclose(xyz[ids][:, [0, 2]], keys / scale, atol=1e-11, rtol=0)
    u[ids[:, None], [0, 2]] = np.stack([lookup[tuple(v)] for v in keys])
    for a, (i, j) in enumerate(((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)), 4):
        np.testing.assert_allclose(
            xyz[tets[:, a]], (p[:, i] + p[:, j]) / 2, rtol=0, atol=1e-12
        )
        u[tets[:, a]] = (u[tets[:, i]] + u[tets[:, j]]) / 2
    problem = {
        "schema": "soil-fem-mc-virtual-work-bound/1",
        "water_policy": "dry",
        "constraints": constraints,
        "physical_nodal_force_kn": g.ravel().tolist(),
        "active_elements": [True] * len(tets),
        "materials": [{"id": 1, "parameters": mc}],
        "virtual_displacement_m": u.tolist(),
    }
    dest.mkdir(parents=True)
    for name, item in [("mesh", mesh), ("problem", problem)]:
        (dest / (name + ".json")).write_text(
            json.dumps(item, allow_nan=False), encoding="utf8"
        )
    subprocess.run(
        [
            exe,
            "mc-virtual-work-bound",
            dest / "mesh.json",
            dest / "problem.json",
            dest / "raw.json",
        ],
        check=True,
    )
    result = read(dest / "raw.json")
    assert result["complete_point_audit"], result["assessment"]
    cert = result["assessment"]["certificate"]
    assert cert["all_constrained_components_exactly_zero"]
    assert (
        cert["excludes_admissible_discrete_equilibrium"]
        and not cert["continuum_collapse_or_stability_certified"]
    )
    assert cert["integration_points"] == len(tets) * 27 == len(result["point_checks"])
    assert all(
        q["accepted_finite_support"] and q["weight_m3"] > 0
        for q in result["point_checks"]
    )
    ratio = (
        cert["maximum_admissible_internal_virtual_work_kn_m"]
        / cert["external_virtual_work_kn_m"]
    )
    assert abs(ratio - estimate["ratio_upper"]) < 2e-10
    return cert
