"""Reapply friction to all 42,560 points after a fixed-shear normal correction."""

import argparse
import json
from pathlib import Path

import numpy as np
from normal_correct import HERE, SECOND, TOL, exact, geometry, maps, paths, read_loads
from traction_replay import (
    HASHES,
    WIDTH,
    balance,
    balance_inputs,
    digest,
    integrate,
    material,
)


def fine(g, side, folders):
    # traction_replay adds the displacement audit directory to sys.path.
    from audit import surface

    n, sha, clock, u, ids, other, ix = list(paths(g, side, folders))[-1]
    folder = folders[1] / side
    prior = json.loads((SECOND / side / "audit.json").read_bytes())
    if (
        n != 42560
        or prior["sign"] != side
        or prior["files"]["kinematics.npz"] != sha
        or not 0 <= prior["max_replayed_force"] < TOL
    ):
        raise ValueError("unverified fine path")
    for name, d in prior["files"].items():
        if digest(folder / name) != d:
            raise ValueError("different accepted path")
    active = surface(side, 2)
    for key in ("k", "initial", "load", "nodes", "constraint"):
        np.testing.assert_array_equal(getattr(active, key), getattr(g, key))
    shape = np.ascontiguousarray(active.scalar_c[:, ids])
    np.testing.assert_array_equal(shape, -active.scalar_c[:, other])
    np.testing.assert_allclose(shape.sum(axis=1), 1.0, atol=3e-14, rtol=0)
    np.testing.assert_allclose(
        shape @ g.nodes[ids], active.positions, atol=3e-14, rtol=0
    )
    np.testing.assert_allclose(
        active.system.normal, np.tile([0, 0, 1], (n, 1)), rtol=0, atol=1e-14
    )
    with np.load(folder / "principal.npz", allow_pickle=False) as z:
        sampled = {name: z[name] for name in z.files}
    np.testing.assert_array_equal(sampled["position"], g.positions)
    np.testing.assert_array_equal(sampled["weight"], g.area)
    return clock, u, ids, other, ix, shape, active.area, sampled, prior


def trace(u, ids, other):
    nodes = u.reshape(len(u), -1, 3)
    return nodes[:, ids] - nodes[:, other]


def passive(jumps, shape, anchors):
    old = np.zeros((len(shape), 3))
    tau = slip = np.zeros((len(shape), 2))
    saved = []
    status = []
    for j, t in zip(jumps, anchors, strict=True):
        target = shape @ j
        n = np.maximum(1, np.ceil(np.linalg.norm(target - old, axis=1) / WIDTH)).astype(
            int
        )
        q, ds, st = material(old, target, tau, n)
        slip = slip + ds
        tau = q[:, :2]
        old = target
        if t:
            saved.append(slip)
            status.append(st)
    return np.stack(saved), np.stack(status)


def corrected(g, side, ids, other, u, corr, pressure, ix, stop):
    report = json.loads((HERE / "normal-correct.json").read_bytes())["sides"][side]
    file = corr / (side + ".npz")
    source = pressure / (side + "-42560.npz")
    if (
        digest(file) != report["corrections_sha256"]
        or digest(source) != report["pressure_sha256"]
    ):
        raise ValueError("different corrections")
    free, k, b, _, _ = maps(g, ids, other)
    with np.load(file, allow_pickle=False) as z:
        delta = -z["coefficients"] @ np.linalg.solve(k, b.T).T
        steps = z["steps"]
        np.testing.assert_allclose(
            np.linalg.norm(delta, axis=1) * 1e9,
            z["displacement_nm"],
            rtol=0,
            atol=1e-12,
        )
        assert not delta[steps == 0].any()
    current = u.copy()
    current[:, free] += delta
    load, radius = read_loads(source, report["source_sha256"])
    gap = trace(current, ids, other)[:, :, 2]
    for i in np.flatnonzero(steps):
        if stop.exists():
            raise InterruptedError("stop during pressure integration")
        load[i], radius[i] = exact(gap[i], ix)
    return current, load, radius, steps


def run(g, side, folders, corr, pressure, out):
    root = out / side
    root.mkdir(parents=True, exist_ok=False)
    stop = out / "stop"
    clock, u, ids, other, ix, shape, w, samples, prior = fine(g, side, folders)
    current, normal, radius, steps = corrected(
        g, side, ids, other, u, corr, pressure, ix, stop
    )
    anchors = (clock[:, 1] * 64) % 1 == 0
    receipt = {
        "side": side,
        "path": prior["files"],
        "normal_sha256": digest(HERE / "normal-correct.json"),
    }
    for label, fields in (("original", u), ("corrected", current)):
        print(side, label, "start", flush=True)
        jumps = trace(fields, ids, other)
        passive_slip, status = passive(jumps, g.scalar_c[:, ids], anchors)
        results, _ = integrate(jumps, shape, {"fine": w}, anchors, stop=stop)
        force, signed, counts = results["fine"]
        before, fixed, scale = balance_inputs(
            g, clock, fields.reshape(-1, 250, 3), ids, other
        )
        discrete = balance(force, before, fixed, scale)
        if label == "original":
            np.testing.assert_allclose(
                passive_slip, samples["slip"][:, :, :2], atol=1e-13, rtol=0
            )
            np.testing.assert_array_equal(status, samples["status"])
            np.testing.assert_allclose(
                signed[anchors],
                samples["signed_area_integral"][:, :2],
                atol=1e-13,
                rtol=0,
            )
            if counts[:, 3].sum() != prior["active_substeps"] or discrete.max() >= TOL:
                raise ValueError(
                    f"fine solution changed: {counts[:, 3].sum()} {discrete.max()}"
                )
            original = force
        else:
            np.testing.assert_array_equal(current[steps == 0], u[steps == 0])
            np.testing.assert_array_equal(
                force[: np.flatnonzero(steps)[0]], original[: np.flatnonzero(steps)[0]]
            )
            fixed_shear = original.copy()
            fixed_shear[:, :, 2] = normal
            shifted = force.copy()
            shifted[:, :, 2] = normal
            np.savez(
                root / "balance.npz",
                clock=clock,
                scale=scale,
                steps=steps,
                radius=radius,
                normal=normal,
                frozen=balance(fixed_shear, before, fixed, scale),
                updated=balance(shifted, before, fixed, scale),
            )
            receipt["balance"] = digest(root / "balance.npz")
        file = root / (label + ".npz")
        np.savez(
            file,
            force=force,
            signed=signed,
            counts=counts,
            passive=passive_slip,
            status=status,
            discrete=discrete,
        )
        receipt[label] = digest(file)
        print(side, label, counts[:, 3].sum(), discrete.max(), flush=True)
    with (root / "summary.json").open("x", encoding="utf8") as f:
        json.dump(receipt, f, indent=2)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("first", "second", "corrections", "pressure", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("--side", choices=HASHES)
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    geom = geometry()
    for tag in [args.side] if args.side else HASHES:
        run(
            geom,
            tag,
            (args.first, args.second),
            args.corrections,
            args.pressure,
            args.output,
        )
