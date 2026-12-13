"""Reassemble nodal forces directly from saved stresses of the dry Tet10 slope."""

import numpy as np
from compare import require


def derivatives(rule, edges):
    # Linear barycentric functions, then quadratic corner and midside nodes.
    r = rule[:, :3]
    bary = np.column_stack((1.0 - r.sum(axis=1), r))[:, :, None]
    d = np.vstack((-np.ones(3), np.eye(3)))
    corners = (4 * bary - 1) * d
    a, b = np.asarray(edges).T
    mid = 4 * (bary[:, a] * d[b] + bary[:, b] * d[a])
    return np.concatenate((corners, mid), axis=1)


def mechanics(section, mesh, coords, run):
    xyz, cells = section.geometry(mesh)
    c = xyz[cells[:, :4]]
    jac = c[:, 1:] - c[:, :1]
    vol = np.abs(np.linalg.det(jac)) / 6
    w = section.quadrature(run["integration_points"], vol, c)
    dn = derivatives(section.volume_rule(), section.EDGES)
    grad = dn @ np.linalg.inv(jac).transpose(0, 2, 1)[:, None]
    geo = run["geostatic"]
    state = geo["last_committed"]
    u = np.asarray(state["displacement_m"])
    load = np.asarray(state["applied_nodal_load_kn"])
    require(
        all(state["active_elements"])
        and not any(state["excavation_release_load_kn"])
        and state["surface_pressure_kpa"] == 0,
        "expected geostatic load only",
    )
    stress = np.array(
        [
            m["effective_stress_compression_positive_kpa"]
            for m in state["material_states"]
        ]
    ).reshape(len(cells), 27, 6)
    sigma = stress[:, :, [[0, 3, 5], [3, 1, 4], [5, 4, 2]]]
    local = -(grad @ (w[:, :, None, None] * sigma)).sum(axis=1)
    internal = np.zeros_like(xyz)
    np.add.at(internal, cells, local)
    free = (load.reshape(-1, 3) - internal)[coords]
    ratio = float(np.linalg.norm(free) / max(np.linalg.norm(load), 1.0))
    du = u[cells].transpose(0, 2, 1)[:, None] @ grad
    strain = np.concatenate(
        (
            np.diagonal(du, axis1=-2, axis2=-1),
            du[:, :, [0, 1, 2], [1, 2, 0]] + du[:, :, [1, 2, 0], [0, 1, 2]],
        ),
        axis=-1,
    )
    peak = float(np.max(np.abs(strain)))
    return ratio, peak


def confirm(geo, ratio, peak):
    # The original incomplete result ends in a rejected attempt.
    target = next(a for a in reversed(geo["attempts"]) if a["accepted"])[
        "relative_force_residual"
    ]
    require(
        0 <= ratio <= 1e-8
        and abs(ratio - target) <= 1e-11
        and 0 <= peak <= 0.05
        and abs(peak - geo["maximum_absolute_engineering_strain_from_seed"]) <= 1e-12,
        "force or strain reconstructed from checkpoint disagrees",
    )
