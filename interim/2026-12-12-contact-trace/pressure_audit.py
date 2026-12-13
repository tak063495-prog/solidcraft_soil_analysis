"""Recover each accepted block and replay the hybrid balance with the 3-D law."""

import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from normal_load import ROOT, SHAPE_NORM, assemble, integrate_load
from normal_paths import DEPTH, KN
from pressure_balance import BLOCK, LABELS, LIMIT, TOL, shear_rule, yield_ratio
from shear_replay import HASHES, WIDTH, digest, fine, geometry, trace
from traction_history import arrays


def blocks(folder, side, source, *, rule=None):
    points = 42560 if rule is None else rule["points"]
    record = json.loads((folder / "record.json").read_bytes())
    if (
        record["side"] != side
        or record.get("shear_quadrature") != rule
        or record["source"] != source["files"]
        or record["state"] != "complete"
        or record["accepted"] != 4156
        or record["columns"] != list(LABELS)
    ):
        raise ValueError("expected complete pressure-balanced history")
    expected = 1
    for row in record["blocks"]:
        last = min(expected + BLOCK - 1, 4156)
        size = last - expected + 1
        name = f"block-{expected:04}-{last:04}.npz"
        if (
            row["first"] != expected
            or row["last"] != last
            or row["file"] != name
            or size <= 0
        ):
            raise ValueError("missing or overlapping block")
        a = arrays(folder / name, row["sha256"])
        for key, shape in (
            ("u", (size, 750)),
            ("steps", (size, len(LABELS))),
            ("signed", (size, 2)),
            ("old", (points, 3)),
            ("tau", (points, 2)),
            ("slip", (points, 2)),
        ):
            if a[key].shape != shape:
                raise ValueError(f"invalid {key} array")
        ratio, linear, y, it, parts, radius, upper, work, cuts = a["steps"].T
        if not (
            np.all((ratio >= 0) & (ratio < TOL))
            and np.all((linear >= 0) & (linear <= TOL))
            and np.max(y) <= 1e-8
            and np.all((it >= 0) & (it < LIMIT))
            and np.min(parts) >= points
            and np.all(radius >= 0)
            and np.all(upper >= ratio)
            and np.min(work) >= -1e-14
            and np.all((cuts >= 0) & (cuts <= 15 * it))
            and all(np.equal(np.floor(v), v).all() for v in (parts, it, cuts))
        ):
            raise ValueError("invalid step diagnostics")
        yield slice(expected - 1, last), a
        expected = last + 1
    if expected != 4157:
        raise ValueError("incomplete accepted sequence")


def law(n):
    return SimpleNamespace(
        normal=np.tile([0.0, 0.0, 1.0], (n, 1)),
        kt=np.full(n, 2e5),
        kn=np.full(n, 1e6),
        mu=np.full(n, 0.3),
    )


def evaluate(g, side, folders, parent, out, *, shear_depth=None):
    from refined import ref

    dst = out / side
    dst.mkdir(parents=True, exist_ok=False)
    folder = parent / side
    first_depth = json.loads((folder / "record.json").read_bytes()).get("depth", DEPTH)
    if first_depth not in (8, 9):
        raise ValueError("unsupported pressure depth")
    clock, u, ids, other, ix, shape, w, _, source = fine(g, side, folders)
    shape, w, rule = shear_rule(ix, shape, w, shear_depth)
    free = np.isnan(g.constraint)
    points = np.vstack([shape, g.scalar_c[:, ids]])
    system = law(len(points))
    old = np.zeros((len(points), 3))
    tau = old.copy()
    slip = old.copy()
    observed = []
    statuses = []
    checks = []
    n = len(shape)
    usage = np.zeros((7, 3), dtype=np.int64)
    worst = np.zeros(3)
    for segment, block in blocks(folder, side, source, rule=rule):
        fields = block["u"]
        np.testing.assert_array_equal(fields[:, ~free], u[segment, ~free])
        jumps = trace(fields, ids, other)
        for j, (v, x) in enumerate(zip(fields, jumps, strict=True)):
            i = segment.start + j
            if i % 32 == 0 and (out / "stop").exists():
                raise InterruptedError("replay stopped")
            stage, t, _ = clock[i]
            target = points @ x
            parts = np.maximum(
                1, np.ceil(np.linalg.norm(target - old, axis=1) / WIDTH)
            ).astype(int)
            if parts[:n].sum() != block["steps"][j, 4]:
                raise ValueError(f"different material partitions at {i + 1}")
            q, inc, st = ref.project(system, old, tau, target[:, None, :], parts)
            tau = q[:, 0]
            slip += inc[:, 0]
            old = target
            usage[int(stage)] += np.bincount(st[:n, 0], minlength=3)
            integral = w @ slip[:n]
            nodal = shape.T @ (w[:, None] * tau[:n])
            m = yield_ratio(g, v)
            load = (1 - t) * g.initial + t * g.load if stage == 0 else g.load
            scale = max(1.0, np.linalg.norm(load))
            base = (g.k @ v + g.initial - load).reshape(-1, 3)
            ratios = []
            values = []
            for depth in (first_depth, first_depth + 1):
                local, err = integrate_load(-(x[ix, 2] @ ROOT.T), depth)
                pressure = -KN * assemble(local, ix)
                radius = err * KN * SHAPE_NORM
                nodal[:, 2] = pressure
                f = base.copy()
                f[ids] += nodal
                f[other] -= nodal
                ratios.append(np.linalg.norm(f.ravel()[free]) / scale)
                values.append((pressure, radius))
            gap = np.linalg.norm(values[0][0] - values[1][0])
            if gap > values[0][1] + values[1][1]:
                raise ValueError("normal load enclosures disjoint")
            first, second = ratios
            adjusted = second + np.sqrt(2) * values[1][1] / scale
            if not (first < TOL and m <= 1e-8 and np.isfinite(adjusted)):
                raise ValueError(f"replayed residual at {i + 1}: {first}")
            np.testing.assert_allclose(
                block["steps"][j, [0, 2, 5, 6]],
                [first, m, values[0][1], first + np.sqrt(2) * values[0][1] / scale],
                rtol=0,
                atol=2e-12,
            )
            np.testing.assert_allclose(
                integral[:2], block["signed"][j], rtol=0, atol=1e-13
            )
            checks.append([first, second, adjusted, gap, np.linalg.norm(v - u[i])])
            if t * 64 == int(t * 64):
                observed.append((slip[n:].copy(), integral))
                statuses.append(st[n:, 0].copy())
        for pos, (name, field) in enumerate(
            (("old", old[:n]), ("tau", tau[:n, :2]), ("slip", slip[:n, :2]))
        ):
            worst[pos] = max(worst[pos], np.max(abs(block[name] - field)))
        if segment.stop % 512 == 0 or segment.stop == 4156:
            print(side, segment.stop, worst, flush=True)
    if not np.all(worst < [1e-13, 1e-8, 1e-13]) or len(observed) != 448:
        raise ValueError("inconsistent saved material path")
    probes, signed = map(np.stack, zip(*observed, strict=True))
    np.savez_compressed(
        dst / "principal.npz",
        slip=probes,
        signed_area_integral=signed,
        status=statuses,
        weight=g.area,
        position=g.positions,
        parent=g.parents,
    )
    np.savez(dst / "replay.npz", checks=checks, counts=usage, max_abs=worst)
    report = {
        "side": side,
        "record": digest(folder / "record.json"),
        "principal": digest(dst / "principal.npz"),
        "replay": digest(dst / "replay.npz"),
    }
    with (dst / "audit.json").open("x", encoding="utf8") as file:
        json.dump(report, file, indent=2)
    print(report, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("first", "second", "solved", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("side", choices=HASHES)
    cli.add_argument("--shear-depth", type=int, choices=(3, 4, 5, 6))
    args = cli.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    evaluate(
        geometry(),
        args.side,
        (args.first, args.second),
        args.solved,
        args.output,
        shear_depth=args.shear_depth,
    )
