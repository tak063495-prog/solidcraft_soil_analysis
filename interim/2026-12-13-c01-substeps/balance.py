"""Reassemble C-01 equilibrium from the saved GP stresses and contact tractions.

Use independent analytic clipped-cell pore forces. Do not use the stored
reaction as a source of internal or applied force. This audit is limited to
fixed-domain, elastic-branch MC paths on this same wet column.
"""

import numpy as np

from uniform import GROUND, MESH, Fields, read, require

LIMITS = {
    "force_residual_ratio": 1e-10,
    "reaction_component_kn": 1e-8,
    "boundary_m": 1e-10,
    "jump_m": 1e-10,
    "stress_kpa": 1e-7,
    "normal_kpa": 1e-7,
    "friction_excess_kpa": 1e-7,
    "normal_slip_m": 1e-10,
    "slip_length_excess_m": 1e-10,
    "work_kpa_m": 1e-8,
    "water_load_kn": 1e-8,
    "contact_pressure_kpa": 1e-8,
}


def maximum(a):
    return float(np.max(np.abs(a)))


def enforce(values):
    require(set(values) == set(LIMITS), "missing mechanics check")
    for key, val in values.items():
        require(0 <= val <= LIMITS[key], f"{key} failed: {val}")


def reassemble(history, case):
    n = history.n
    source = Fields(history.folder, n, "native")
    mesh, ground = read(MESH), read(GROUND)
    prior = source.study.prior
    op = prior.operators(mesh, ground, case, "cut")
    s = op.system
    geo = ground["initialization"]["geostatic"]
    require(
        geo["initial_boundary_factor"] == 0 and not op.boundary.any(),
        "unsupported load path",
    )
    require(history.count > 0, "no accepted grid")
    # The fixture contains one active MC body on either side of the joint.
    # Recover B matrices and initial stresses from the two input files.
    mats = {m["id"]: m["mohr_coulomb"] for m in ground["materials"]}
    regions = {r["id"]: r["body"] for r in mesh["regions"]}
    totals = np.zeros_like(op.base)
    ops = []
    for e, (q, ids) in enumerate(op.ops):
        material = mats[mesh["material_ids"][e]]
        elastic = source.study.fem.elastic_tensor(
            material["young_kpa"], material["poisson"]
        )
        initial = geo["seed"]["states"][regions[mesh["region_ids"][e]]]
        sig0 = np.asarray(initial["effective_stress_compression_positive_kpa"])
        totals[ids] += prior.cut_force(mesh, e, op.level, op.water.gamma)[
            "force"
        ].ravel()
        ops.append((ids, q["b"], q["weight"], elastic, sig0))
    # Projection from unconstrained force to the original free equations.
    projection = np.stack([op.reduce(v) for v in np.eye(op.base.size)])
    c = s.c.reshape(-1, op.base.size)
    target = [0.0] + [stage["target_factor"] for stage in case["stages"]]
    limits = {key: 0.0 for key in LIMITS}
    stage_reports = []

    def field(k):
        return history.grid(k, n)[sl]

    for j, stop in enumerate(target):
        sl = slice(j * n, (j + 1) * n)
        u = field("u")
        if not len(u):
            break
        flat = u.reshape(len(u), -1)
        fraction = np.arange(1, len(u) + 1) / n
        start = target[j - 1] if j else 0.0
        factor = start + (stop - start) * fraction
        boundary_error = 0.0
        for bc in case["boundary"]["constraints"]:
            require(not any(bc["gradient"]), "nonuniform constraint")
            values = u[:, mesh["node_sets"][bc["node_set"]], :] @ np.asarray(
                bc["direction"]
            )
            boundary_error = max(
                boundary_error, maximum(values - bc["value_m"] * factor[:, None])
            )
        require(
            not field("material_return").any()
            and not field("plastic_strain").any()
            and not field("plastic_work").any()
            and not field("equivalent_plastic_strain").any(),
            "bulk plasticity outside audit scope",
        )
        stress = field("stress")
        internal = np.broadcast_to(totals, flat.shape).copy()
        err = 0.0
        for ei, (ids, b, w, d, sig0) in enumerate(ops):
            gp = stress[:, 27 * ei : 27 * (ei + 1)]
            strain = (flat[:, ids] @ b.reshape(-1, len(ids)).T).reshape(gp.shape)
            err = max(err, maximum(gp - (sig0 - strain @ d.T)))
            internal[:, ids] -= (gp * w[None, :, None]).reshape(len(u), -1) @ b.reshape(
                -1, len(ids)
            )
        traction = field("traction")
        internal += (traction * s.weight[None, :, None]).reshape(len(u), -1) @ c
        applied = np.broadcast_to(op.base, internal.shape).copy()
        if j == 0:
            applied += (1.0 - fraction[:, None]) * op.holding
        residual = internal - applied
        free_ratio = np.linalg.norm(residual @ projection, axis=1) / np.maximum(
            1.0, np.linalg.norm(applied, axis=1)
        )
        jumps = (flat @ c.T).reshape(traction.shape)
        gap = (jumps * s.normal).sum(axis=-1)
        qn = (traction * s.normal).sum(axis=-1)
        tau = traction - qn[:, :, None] * s.normal
        tau2 = (tau * tau).sum(axis=-1)
        slip = field("plastic_slip")
        elastic = qn**2 / (2 * s.kn) + tau2 / (2 * s.kt)
        row = dict(
            force_residual_ratio=float(free_ratio.max()),
            reaction_component_kn=maximum(
                residual - field("reaction").reshape(flat.shape)
            ),
            boundary_m=boundary_error,
            jump_m=max(maximum(jumps - field("jump")), maximum(gap - field("gap"))),
            stress_kpa=err,
            normal_kpa=maximum(qn - s.kn * np.minimum(gap, 0.0)),
            friction_excess_kpa=max(0.0, float((np.sqrt(tau2) + s.mu * qn).max())),
            normal_slip_m=maximum((slip * s.normal).sum(axis=-1)),
            slip_length_excess_m=max(
                0.0, float((np.linalg.norm(slip, axis=-1) - field("accumulated")).max())
            ),
            work_kpa_m=max(
                maximum(elastic - field("elastic_energy")),
                maximum(
                    elastic
                    + field("plastic_dissipation")
                    + field("numerical_dissipation")
                    - field("endpoint_work")
                ),
            ),
            water_load_kn=maximum(field("water_load") - op.interface["load"]),
            contact_pressure_kpa=maximum(
                field("physical_pressure") - op.interface["pressure"]
            ),
        )
        enforce(row)
        stage_reports.append(
            dict(
                stage_index=j,
                points=len(u),
                peak_force_sample=int(np.argmax(free_ratio)) + 1,
                **row,
            )
        )
        limits = {k: max(limits[k], v) for k, v in row.items()}
    require(
        sum(s["points"] for s in stage_reports) == history.count, "unexamined frames"
    )
    return dict(measured=history.count, maxima=limits, stages=stage_reports)
