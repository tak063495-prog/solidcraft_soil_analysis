"""Independent full-width assembly for paired Tet10 fields and reflected slab fields."""

import numpy as np
from audit_managed import require
from fem_reference import Geometry
from griffiths_half import correspondence
from mc_reference import normalized_yield
from reflected_points import REVERSE_Z, TENSOR_SIGNS
from slope_section import point_fields, quadrature


def state_fields(state, n):
    materials, equivalent = point_fields(state, n)
    fields = {"u": np.asarray(state["displacement_m"], float), "eq": equivalent}
    for k, name in (
        ("s", "effective_stress_compression_positive_kpa"),
        ("p", "plastic_strain_compression_positive"),
        ("work", "plastic_work_kpa"),
        ("branch", "last_return"),
    ):
        raw = np.array([p[name] for p in materials], object if k == "branch" else float)
        fields[k] = raw.reshape((n, 27, 6) if k in ("s", "p") else (n, 27))
    require(
        all(np.isfinite(v).all() for k, v in fields.items() if k != "branch")
        and (fields["work"] >= -1e-9).all(),
        "invalid state quantities",
    )
    return fields


def reflect(fields, layers):
    a, b = layers
    u = fields["u"]
    require(
        u.shape == (len(a), 3) and np.all(u[:, 1] == 0), "unexpected transverse motion"
    )
    v = np.empty((max(layers.ravel()) + 1, 3))
    v[a] = v[b] = u
    result = {"u": v}
    for k, data in fields.items():
        if k == "u":
            continue
        high = data[:, REVERSE_Z]
        if k in ("s", "p"):
            high = high * TENSOR_SIGNS
        result[k] = np.concatenate((data, high))
    return result


def delta(a, b):
    require(
        a.keys() == b.keys() and all(a[k].shape == b[k].shape for k in a),
        "different shapes",
    )
    return {
        "max_displacement_mm": float(
            np.linalg.norm(a["u"] - b["u"], axis=1).max() * 1000
        ),
        "max_stress_component_kpa": float(np.max(np.abs(a["s"] - b["s"]))),
        "max_plastic_component": float(np.max(np.abs(a["p"] - b["p"]))),
        "max_equivalent_plastic_strain": float(np.max(np.abs(a["eq"] - b["eq"]))),
        "max_plastic_work_kpa": float(np.max(np.abs(a["work"] - b["work"]))),
        "return_mismatches": int((a["branch"] != b["branch"]).sum()),
    }


def compliance(s, material):
    nu = material["poisson"]
    e = s * ((1 + nu) / material["young_kpa"])
    e[..., :3] -= s[..., :3].sum(axis=-1, keepdims=True) * (nu / material["young_kpa"])
    e[..., 3:] *= 2
    return e


class Assembly:
    """Use the paired mesh itself for both fields, including its free midplane rows."""

    def __init__(self, mesh, ground):
        self.mesh = mesh
        material = ground["materials"][0]
        self.mc = material["mohr_coulomb"]
        require(
            ground["initialization"]["water_level_m"] is None
            and material["unit_weight_kn_m3"] == 20
            and mesh["material_ids"] == [material["id"]] * len(mesh["tetrahedra"]),
            "expected dry homogeneous slope",
        )
        xyz = np.asarray(mesh["nodes"], float)
        self.nodes = np.asarray(mesh["tetrahedra10"])
        self.corners = xyz[self.nodes[:, :4]]
        self.volumes = np.linalg.det(self.corners[:, 1:] - self.corners[:, :1]) / 6
        require((self.volumes > 0).all(), "invalid element")
        self.fixed = np.zeros_like(xyz, dtype=bool)
        self.fixed[:, 1] = True
        for k, name in ((0, "fixed_x"), (2, "fixed_z")):
            self.fixed[mesh["node_sets"][name], k] = True
        # Exact integrals of quadratic corners (-V/20) and edge nodes (V/5).
        self.gravity = np.zeros_like(xyz)
        factors = np.array([1] * 4 + [-4] * 6)
        np.add.at(self.gravity[:, 2], self.nodes, self.volumes[:, None] * factors)
        self.midplane = xyz[:, 1] == 0.5
        geom = Geometry(mesh)
        blocks = [geom.volume(i) for i in range(len(self.nodes))]
        self.b = np.stack([item["b"] for item in blocks])
        self.weights = np.stack([item["weight"] for item in blocks])

    def check_run(self, run, fields):
        w = quadrature(run["integration_points"], self.volumes, self.corners)
        require(np.allclose(w, self.weights, rtol=1e-11, atol=0), "quadrature mismatch")
        geo = run["geostatic"]
        load = geo["last_committed"]["applied_nodal_load_kn"]
        require(
            np.allclose(
                load, self.gravity.ravel() * geo["progress"], rtol=1e-11, atol=1e-10
            ),
            "different gravity load",
        )
        stats = self.equilibrium(fields, geo["progress"])
        require(stats["force_passed"], "measured equilibrium failed")
        return stats

    def equilibrium(self, fields, progress):
        u, s = fields["u"], fields["s"]
        require(
            0 < progress <= 1
            and u.shape == self.fixed.shape
            and np.all(u[self.fixed] == 0),
            "different load or restraints",
        )
        loads = progress * self.gravity
        ue = u[self.nodes].reshape(len(self.nodes), 30)
        strain = -np.einsum("eqai,ei->eqa", self.b, ue)
        error = float(np.abs(strain - compliance(s, self.mc) - fields["p"]).max())
        peak = float(np.abs(strain).max())
        y = float(normalized_yield(self.mc, s.reshape(-1, 6)).max())
        require(
            error < 1e-11 and peak <= 0.05 and y <= 1e-8,
            "inconsistent stress, strain or yield",
        )
        internal = -np.einsum("eqai,eqa,eq->ei", self.b, s, self.weights)
        residual = loads.copy()
        np.add.at(residual, self.nodes, -internal.reshape(len(self.nodes), 10, 3))
        residual[self.fixed] = 0
        scale = np.linalg.norm(loads)
        ratio = float(np.linalg.norm(residual) / scale)
        middle = float(np.linalg.norm(residual[self.midplane]) / scale)
        return {
            "relative_force": ratio,
            "central_rows_over_load": middle,
            "force_passed": ratio <= 1e-8,
            "max_strain": peak,
            "max_strain_error": error,
            "max_normalized_yield": y,
            "vertical_kn": float(loads[:, 2].sum()),
        }


def mapping(half, paired):
    layers = correspondence(half.mesh, paired.mesh)
    require(
        np.allclose(
            half.weights, paired.weights[: len(half.nodes)], rtol=1e-12, atol=0
        ),
        "different front quadrature",
    )
    return layers
