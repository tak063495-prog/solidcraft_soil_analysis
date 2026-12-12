"""Run the native P4/N512 cycle with only the active contact quadrature changed.

Adapted from remaining-p3/c02_run.py. Keep the original full-space audit
and the Q10 surface load, even when changing the contact integration rule.
"""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time
import numpy as np
from scipy.linalg import cho_factor, cho_solve

HERE = Path(__file__).resolve().parent
P3 = HERE.with_name("2026-11-25-remaining-p3")
sys.path.insert(0, str(P3))
from c02_run import geometry, ref, P1

sys.path.insert(0, str(HERE.parents[1] / "tools"))
import wet_contact_rules as rules


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(work, out, binary, order, rule="duffy"):
    binary_digest = sha(binary)
    degree, n, sub = 4, 512, 2
    start = time.monotonic()
    work.mkdir(parents=True)
    out.mkdir(parents=True)
    inputs = [
        json.loads((ref.ROOT / "examples" / (s + ".json")).read_bytes())
        for s in (
            "joint-water-column-tet10-mesh",
            "ground-joint-water-mc",
            "stages-joint-water-cycle",
        )
    ]
    mesh, _, case = inputs
    g = geometry(inputs, degree, 10)
    active = (
        g
        if (order, rule) == (10, "duffy")
        else rules.build(inputs, degree, order, rule, geometry)
    )
    for k in ["k", "constraint", "nodes", "initial"]:
        np.testing.assert_array_equal(getattr(g, k), getattr(active, k))
    np.testing.assert_allclose(active.load, g.load, rtol=0, atol=1e-11)
    assert active.area.shape == (rules.points(order, rule),) and np.all(active.area > 0)
    np.testing.assert_allclose(
        np.bincount(active.parents, weights=active.area), [0.5, 0.5], atol=1e-13, rtol=0
    )
    common = geometry(inputs, degree, 6)
    free = np.isnan(g.constraint)
    fixed = np.nan_to_num(g.constraint)
    face = np.any(g.scalar_c != 0, axis=0)
    np.testing.assert_array_equal(face, np.any(active.scalar_c != 0, axis=0))
    a = np.flatnonzero(np.repeat(face, 3))
    i = np.flatnonzero(free & ~np.repeat(face, 3))
    assert free[a].all() and not np.any(common.scalar_c[:, ~face])
    kai = g.k[np.ix_(a, i)]
    inside = cho_factor(g.k[np.ix_(i, i)])
    lift = cho_solve(inside, kai.T)
    schur = g.k[np.ix_(a, a)] - kai @ lift
    drive, boundary = g.load - g.initial, -g.k @ fixed

    def reduce(f):
        return (f[a] - kai @ cho_solve(inside, f[i])).tolist()

    switches = json.loads((P1 / "c02/summary.json").read_bytes())[
        "refined_base_intervals"
    ]
    stages = ["geostatic"] + [s["name"] for s in case["stages"]]
    targets = [0.0] + [s["target_factor"] for s in case["stages"]]
    grids = []
    for name in stages:
        grid = []
        for k in range(1, n + 1):
            base = (256 * k + n - 1) // n
            split = sub if name == "reverse" or base in switches[name] else 1
            grid.extend((k - 1 + j / split) / n for j in range(1, split + 1))
        assert len(grid) <= (2065 * len(mesh["tetrahedra"]) + 11) // 12
        grids.append(grid)
    data = dict(
        elements=len(mesh["tetrahedra"]),
        stiffness=schur.tolist(),
        rhs_load=reduce(drive),
        rhs_boundary=reduce(boundary),
        load=g.load.tolist(),
        initial=g.initial.tolist(),
        trace=active.scalar_c[:, face].tolist(),
        observation=common.scalar_c[:, face].tolist(),
        normal=active.system.normal.tolist(),
        observation_normal=common.system.normal.tolist(),
        material=case["joint_system"]["joints"][0]["material"],
        area=active.area.tolist(),
        targets=targets,
        grids=grids,
    )
    model, raw = work / "operators.json", work / "steps.jsonl"
    model.write_text(json.dumps(data))
    subprocess.run([binary, "study-joint-p-cycle", model, raw], check=True)
    if sha(binary) != binary_digest:
        raise ValueError("solver changed")
    samples, total, steps = [], [], []
    inner_load, inner_bc = (cho_solve(inside, f[i]) for f in (drive, boundary))
    c = np.kron(active.scalar_c[:, face], np.eye(3))
    with raw.open() as f:
        for phase, grid in enumerate(grids):
            origin = targets[phase - 1] if phase else 0.0
            for t in grid:
                row = json.loads(next(f))
                assert (row["phase"], row["t"]) == (phase, t)
                x = np.asarray(row["x"])
                frac = t if phase == 0 else 1.0
                factor = origin + (targets[phase] - origin) * t
                u = factor * fixed
                u[a] = x
                u[i] = frac * inner_load + factor * inner_bc - lift @ x
                force = g.k @ u - frac * drive
                force[a] += (
                    c.T @ (np.asarray(row["traction"]) * active.area[:, None]).ravel()
                )
                rel = np.linalg.norm(force[free]) / max(
                    1.0, np.linalg.norm(g.initial + frac * drive)
                )
                y = max(
                    float(np.max(ref.normalized_yield(mc, s0 - (b @ u[dofs]) @ d.T)))
                    for b, dofs, d, s0, mc in g.operators
                )
                assert rel < 1e-10 and y <= 1e-8, (phase, t, rel, y)
                steps.append([phase, t, rel, row["linear"], y, row["iterations"]])
                if t * 64 == int(t * 64):
                    samples.append(row["slip"])
                    total.append(row["integral"])
        assert not f.readline()
    with np.load(P3 / "c02/p4/increments.npz") as saved:
        np.testing.assert_array_equal(
            np.asarray(steps)[:, :2],
            saved["phase_t_fullforce_linear_yield_iterations"][:, :2],
        )
    assert len(steps) == 4156
    assert len(samples) == len(total) == 448
    np.savez_compressed(
        out / "principal.npz",
        slip=samples,
        signed_area_integral=total,
        weight=common.area,
        position=common.positions,
        parent=common.parents,
    )
    np.savez_compressed(
        out / "increments.npz", phase_t_fullforce_linear_yield_iterations=steps
    )
    report = dict(
        degree=degree,
        base_steps=n,
        switch_reverse_split=sub,
        active_face_order=order,
        active_points=len(active.area),
        load_face_order=10,
        solver_sha256=binary_digest,
        operators_sha256=sha(model),
        steps_sha256=sha(raw),
        principal_sha256=sha(out / "principal.npz"),
        increments_sha256=sha(out / "increments.npz"),
        volume_order=max(5, degree + 1),
        elements=len(mesh["tetrahedra"]),
        dofs=g.nodes.size,
        attempts_per_stage=list(map(len, grids)),
        accepted=len(steps),
        anchors=len(samples),
        max_force=max(s[2] for s in steps),
        max_linear=max(s[3] for s in steps),
        max_bulk_yield=max(s[4] for s in steps),
        seconds=time.monotonic() - start,
    )
    if rule != "duffy":
        report["contact_rule"] = rule
    (out / "cost.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", newline="\n"
    )
    print(report, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("requires assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("orders", nargs="+", type=int, choices=range(10, 41))
    parser.add_argument("--rule", choices=rules.RULES, default="duffy")
    args = parser.parse_args()
    for order in args.orders:
        run(
            args.output / f"raw-{order}",
            args.output / f"q{order}",
            args.binary.resolve(),
            order,
            args.rule,
        )
