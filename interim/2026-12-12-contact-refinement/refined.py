"""Re-equilibrate on every child of both P8 shifted meshes.

Use only the P3 clock, P8 tiling, input geometry and the independent Python
constitutive update. Displacements and histories start at zero. The repeated
trace columns of coincident faces are factored only for tangent assembly.
"""

import argparse
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.linalg import cho_factor, cho_solve

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "tools"), str(HERE.with_name("2026-11-26-remaining-p8"))]
from compare_wet_joint_quadrature import CLOCK_SHA, P3, P8, STEPS, arrays, sha
from face_pair import geometry, p6

ref = p6.face.ref

TILES = {
    "plus": "518e13a45fa0033b1e5f0dc5e15a4088fe681e9ec5e12e80fc39944a9cb96b58",
    "minus": "557f118fff72b99a5d3c83a5ddadf52924ca88f75720f6d27e0ca77a75aa7313",
}


def surface(sign, refinements=1):
    if refinements not in (1, 2):
        raise ValueError("expected one or two uniform refinements")
    raw = (P8 / sign / "tiles.json").read_bytes().replace(b"\r\n", b"\n")
    if hashlib.sha256(raw).hexdigest() != TILES[sign]:
        raise ValueError("P8 tile archive changed")
    table = json.loads(raw)
    np.testing.assert_array_equal(
        table["shift_m"], (1 if sign == "plus" else -1) * np.array([1 / 16, 1 / 32])
    )
    # geometry() already splits each supplied leaf once. For a second
    # refinement, split the archived triangles first, preserving their order.
    if refinements == 2:
        for face in table["faces"]:
            face["leaves"] = [
                child for tile in face["leaves"] for child in p6.split(np.array(tile))
            ]
    g = geometry(table["faces"])
    assert len(g.area) == 2660 * 4**refinements and g.area.min() > 0
    np.testing.assert_allclose(
        [math.fsum(g.area[g.parents == i]) for i in (0, 1)],
        [0.5, 0.5],
        atol=1e-13,
        rtol=0,
    )
    # Independent moments for the complete physical unit square.
    x, y = g.positions[:, :2].T
    for k in range(6):
        for j in range(6 - k):
            assert abs(g.area @ (x**k * y**j) - 1 / ((k + 1) * (j + 1))) < 1e-13
    return g


class Trace:
    """Store the unique signed trace and map it to full interface DOFs."""

    def __init__(self, c):
        if c.ndim != 2 or c.shape[1] % 2 or not np.isfinite(c).all():
            raise ValueError("expected a finite paired trace")
        free = set(range(c.shape[1]))
        left, right = [], []
        while free:
            i = min(free)
            free.remove(i)
            if not c[:, i].any():
                raise ValueError("inactive column")
            matches = [j for j in free if np.array_equal(c[:, i], -c[:, j])]
            if len(matches) != 1:
                raise ValueError("missing or ambiguous partner")
            j = matches[0]
            free.remove(j)
            left.append(i)
            right.append(j)
        self.c = np.ascontiguousarray(c[:, left])
        self.rows = [
            (np.array(nodes)[:, None] * 3 + np.arange(3)).ravel()
            for nodes in (left, right)
        ]

    def tangent(self, local, weight):
        p = 3 * self.c.shape[1]
        values = np.empty((p, p))
        for a in range(3):
            for b in range(3):
                factor = weight * local[:, a, b]
                values[a::3, b::3] = self.c.T @ (factor[:, None] * self.c)
        full = np.empty((2 * p, 2 * p))
        for i, ii in enumerate(self.rows):
            for j, jj in enumerate(self.rows):
                full[np.ix_(ii, jj)] = values if i == j else -values
        return full


def integrate(sign, out, refinements=1):
    started = time.monotonic()
    table = arrays(P3 / "increments.npz", CLOCK_SHA)[
        "phase_t_fullforce_linear_yield_iterations"
    ]
    clock = table[:, :2]
    assert (
        clock.shape == (4156, 2)
        and [int(np.sum(clock[:, 0] == i)) for i in range(7)] == STEPS
    )
    mesh, ground, case = [
        json.loads((ROOT / "examples" / (s + ".json")).read_bytes())
        for s in (
            "joint-water-column-tet10-mesh",
            "ground-joint-water-mc",
            "stages-joint-water-cycle",
        )
    ]
    g = surface(sign, refinements)
    passive = ref.geometry(mesh, ground, case, 4, 6)
    free = np.isnan(g.constraint)
    fixed = np.nan_to_num(g.constraint)
    cols = np.any(g.scalar_c != 0, axis=0)
    a = np.flatnonzero(np.repeat(cols, 3))
    i = np.flatnonzero(free & ~np.repeat(cols, 3))
    assert (
        len(mesh["tetrahedra"]) == 12
        and free[a].all()
        and len(a) == 150
        and len(i) == 450
    )
    kai = g.k[np.ix_(a, i)]
    bulk = cho_factor(g.k[np.ix_(i, i)])
    lift = cho_solve(bulk, kai.T)
    stiff = g.k[np.ix_(a, a)] - kai @ lift
    c = np.ascontiguousarray(g.scalar_c[:, cols])
    trace = Trace(c)
    n = len(g.area)
    old = traction = plastic = np.zeros((n, 3))
    po = pq = ps = np.zeros((len(passive.area), 3))
    gfixed = g.k @ fixed
    u = np.zeros_like(fixed)
    targets = [0.0] + [s["target_factor"] for s in case["stages"]]
    width = 5e-5
    offsets = np.concatenate((np.eye(3), -np.eye(3))) * 2e-9
    observations, integrals, states, steps, fields = [], [], [], [], []
    out.mkdir(parents=True, exist_ok=False)
    for idx, (phase, t) in enumerate(clock, 1):
        phase = int(phase)
        origin = targets[phase - 1] if phase else 0.0
        factor = origin + (targets[phase] - origin) * t
        load = g.load + ((1 - t) * (g.initial - g.load) if phase == 0 else 0.0)
        rhs = load - g.initial - factor * gfixed
        inner = cho_solve(bulk, rhs[i])
        reduced = rhs[a] - kai @ inner
        scale = max(1.0, np.linalg.norm(load))
        counts = np.ones(n, dtype=int)
        x = u[a].copy()

        # The material subdivision may be increased during Newton. Use the
        # current counts for all evaluations, including the line search.
        def evaluate(x, counts, old=old, traction=traction, reduced=reduced):
            jump = c @ x.reshape(-1, 3)
            q, flow, status = ref.project(
                g.system, old, traction, jump[:, None, :], counts
            )
            residual = stiff @ x + (c.T @ (q[:, 0] * g.area[:, None])).ravel() - reduced
            return jump, q[:, 0], flow[:, 0], status[:, 0], residual

        max_linear = 0.0
        for iteration in range(60):
            jump, q, flow, _status, res = evaluate(x, counts)
            norm = np.linalg.norm(res)
            if norm < 1e-10 * scale:
                needed = np.maximum(
                    1, np.ceil(np.linalg.norm(jump - old, axis=1) / width)
                ).astype(int)
                if np.any(needed > counts):
                    counts = np.maximum(counts, needed)
                    continue
                break
            probes = jump[:, None, :] + offsets
            probe, _, _ = ref.project(g.system, old, traction, probes, counts)
            local = ((probe[:, :3] - probe[:, 3:]) / 4e-9).transpose(0, 2, 1)
            jac = stiff + trace.tangent(local, g.area)
            dx = np.linalg.solve(jac, -res)
            linear = np.linalg.norm(jac @ dx + res) / max(norm, 1e-30)
            assert linear <= 1e-10
            max_linear = max(max_linear, linear)
            for power in range(16):
                candidate = x + dx / 2**power
                if np.linalg.norm(evaluate(candidate, counts)[-1]) < norm:
                    x = candidate
                    break
            else:
                raise ArithmeticError(f"line search failed at {idx}")
        else:
            raise ArithmeticError(f"Newton cap at {idx}")
        u = fixed * factor
        u[a] = x
        u[i] = inner - lift @ x
        # Full-space audit uses neither paired columns nor the Schur complement.
        residual = (
            g.k @ u + g.initial - load + (g.scalar_c.T @ (g.area[:, None] * q)).ravel()
        )
        relative = float(np.linalg.norm(residual[free]) / scale)
        y = max(
            float(np.max(ref.normalized_yield(mc, s0 - (b @ u[dofs]) @ d.T)))
            for b, dofs, d, s0, mc in g.operators
        )
        work = float(np.min((flow * q).sum(axis=1)))
        assert (
            relative < 1e-10 and y <= 1e-8 and np.isfinite([relative, y, work]).all()
        ), (idx, relative, y)
        steps.append(
            [phase, t, relative, max_linear, y, iteration, int(counts.sum()), work]
        )
        fields.append(u)
        old, traction, plastic = jump, q, plastic + flow
        target = passive.scalar_c @ u.reshape(-1, 3)
        count = np.maximum(
            1, np.ceil(np.linalg.norm(target - po, axis=1) / width)
        ).astype(int)
        qt, inc, st = ref.project(passive.system, po, pq, target[:, None, :], count)
        po, pq, ps = target, qt[:, 0], ps + inc[:, 0]
        if t * 64 == int(t * 64):
            observations.append(ps)
            states.append(st[:, 0].copy())
            integrals.append(g.area @ plastic)
        if idx % 128 == 0 or idx in (1, 4156):
            print(
                sign,
                idx,
                relative,
                iteration,
                round(time.monotonic() - started, 2),
                flush=True,
            )
    assert len(observations) == 448
    np.savez_compressed(
        out / "principal.npz",
        slip=observations,
        signed_area_integral=integrals,
        status=states,
        position=passive.positions,
        parent=passive.parents,
        weight=passive.area,
    )
    np.savez_compressed(out / "steps.npz", increments=steps)
    np.savez_compressed(
        out / "kinematics.npz",
        u=fields,
        clock=np.column_stack([clock, np.full(len(clock), width)]),
    )
    report = {
        "sign": sign,
        "tiles_sha256": TILES[sign],
        "clock_sha256": CLOCK_SHA,
        "files": {
            name: sha(out / name)
            for name in ("principal.npz", "kinematics.npz", "steps.npz")
        },
        "active_points": n,
        "steps": len(steps),
        "observations": len(observations),
        "seconds": time.monotonic() - started,
    }
    with (out / "cost.json").open("x", newline="\n") as f:
        print(json.dumps(report, allow_nan=False, indent=2), file=f)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser()
    cli.add_argument("sign", choices=TILES)
    cli.add_argument("out", type=Path)
    cli.add_argument("--refinements", type=int, choices=(1, 2), default=1)
    args = cli.parse_args()
    integrate(args.sign, args.out, args.refinements)
