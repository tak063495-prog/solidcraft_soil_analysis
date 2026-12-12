"""Independently re-integrate accepted Tri6 slip on native and common displacements."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

from restart import attempts, canonical, load, require, sha

HERE = Path(__file__).resolve().parent
_paths = sys.path.copy()
try:
    sys.path.insert(0, str(HERE.with_name("2026-12-12-contact-refinement")))
    from audit import material
    from response import partition
finally:
    # The P4 study also has a series.py. Keep its imports local to
    # the replay helpers so later imports resolve to this Tri6 study.
    sys.path[:] = _paths

CASES = ("wet-legacy-4", "wet-symmetric-6", "wet-symmetric-24")
COMMON = CASES[-1]
WIDTH = 5e-4
LAW = dict(
    normal_stiffness_kpa_m=1e6, tangential_stiffness_kpa_m=2e5, friction_coefficient=0.3
)


def geometry(layout, n):
    weights = np.array([p["weight_m2"] for p in layout])
    require(np.min(weights) > 0 and abs(weights.sum() - 1) < 1e-12, "wrong area")
    c = np.zeros((len(weights), n))
    for i, p in enumerate(layout):
        require(
            np.linalg.norm(np.asarray(p["normal"]) - [0.0, 0.0, 1.0]) < 1e-12,
            "nonplanar interface",
        )
        require(len(p["shape"]) == 6, "not Tri6")
        for a, b, w in zip(p["nodes_a"], p["nodes_b"], p["shape"], strict=True):
            require(0 <= a < n and 0 <= b < n, "bad index")
            c[i, b] += w
            c[i, a] -= w
    return weights, c


def replay(data, displacements, records=None, *, minimum=False):
    weights, c = data["weights"], data["c"]
    require(c.shape == (len(weights), displacements.shape[1]), "wrong jump map")
    require(
        np.isfinite(c).all() and np.isfinite(displacements).all(),
        "invalid displacement",
    )
    require(np.min(weights) > 0 and abs(weights.sum() - 1) < 1e-12, "wrong area")
    q = np.zeros((len(c), 3))
    last = np.zeros_like(q)
    slip = np.zeros((len(c), 2))
    integral = []
    histories = []
    errors = dict(jump_m=0.0, traction_kpa=0.0, plastic_slip_m=0.0)
    counts = data["counts"]
    require(
        counts.shape == (len(displacements), len(c))
        and counts.dtype.kind in "iu"
        and counts.min() >= 1
        and counts.max() <= 50000,
        "invalid partitions",
    )
    for u, frozen in zip(displacements, counts, strict=True):
        target = c @ u
        required = np.maximum(
            1, np.ceil(np.linalg.norm(target - last, axis=1) / WIDTH)
        ).astype(int)
        if displacements is data["u"]:
            require((frozen >= required).all(), "insufficient native partitions")
        count = required if minimum else frozen
        require(count.max() <= 50000, "excess partitions")
        q, ds, status = material(last, target, q[:, :2], count)
        slip += ds
        histories.append(
            [
                int(count.sum()),
                int(count.min()),
                int(count.max()),
                int(np.sum(frozen > required)),
                int(np.sum(frozen < required)),
                *np.bincount(status, minlength=3).tolist(),
            ]
        )
        integral.append([*(weights @ slip), 0.0])
        if records is not None:
            states = next(records)
            require(len(states) == len(q), "point count")
            for key, v in (
                ("jump_m", target),
                ("traction_kpa", q),
                ("plastic_slip_m", np.column_stack((slip, np.zeros(len(c))))),
            ):
                actual = np.array([s[key] for s in states])
                err = float(np.max(abs(actual - v)))
                require(
                    np.isfinite(err)
                    and err < (1e-8 if key == "traction_kpa" else 1e-13),
                    key,
                )
                errors[key] = max(errors[key], err)
        last = target
    if records is not None:
        require(next(records, None) is None, "extra recorded increment")
    return np.array(integral), histories, errors, q


def recontact(data, u, integrals, q):
    """Independently locate the first crossing on the piecewise linear return."""
    weight, c = data["weights"], data["c"]
    path = np.array([c @ v for v in u[-5:]])
    gap = path[:, :, 2]
    require((gap[0] > 0).all() and (gap[2:] < 0).all(), "not a single recontact")
    k = (gap[1] > 0).astype(int)
    ids = np.arange(len(c))
    a = path[k, ids]
    b = path[k + 1, ids]
    fraction = a[:, 2] / (a[:, 2] - b[:, 2])
    require((fraction >= 0).all() and (fraction <= 1).all(), "invalid gap crossing")
    crossing = a + fraction[:, None] * (b - a)
    require(np.max(abs(crossing[:, 2])) < 1e-14, "crossing above interface")
    entering = weight @ crossing[:, :2]
    leaving = weight @ path[-1, :, :2]
    elastic = weight @ q[:, :2] / LAW["tangential_stiffness_kpa_m"]
    previous = integrals[-5, :2]
    predicted = previous + leaving - entering - elastic
    np.testing.assert_allclose(predicted, integrals[-1, :2], atol=1e-14, rtol=0)
    return dict(
        early=int((k == 0).sum()),
        early_area_m2=float(weight[k == 0].sum()),
        reload_m3=previous.tolist(),
        final_jump_m3=leaving.tolist(),
        crossing_jump_m3=entering.tolist(),
        elastic_m3=elastic.tolist(),
        predicted_m3=predicted.tolist(),
    )


def collect(path, name, output, solver):
    run = load(path / "stage-results.json")
    require(
        run["complete"] and run["provenance"].pop("solver_binary_sha256") == solver,
        "incomplete observer solve",
    )
    series = load(HERE / "series.json")["cases"][name]
    require(
        hashlib.sha256(canonical(run)).hexdigest() == series["stable_sha256"],
        "observer changed solution",
    )
    cfg = run["case"]["joint_system"]
    require(
        cfg["maximum_increment_m"] == WIDTH and cfg["joints"][0]["material"] == LAW,
        "different contact update",
    )
    rows = run["joint_integration_points"]
    require(len(rows) == series["points"], "wrong observed rule")
    stages = [None] + [s["name"] for s in run["case"]["stages"]]
    accepted = [r for r in attempts(run) if r["accepted"]]
    source = path / "accepted.jsonl"
    digest = sha(source)
    clock = []
    u = []
    counts = []
    with source.open() as f:
        for i, (line, a) in enumerate(zip(f, accepted, strict=True)):
            stage, t, v, points, partitions = json.loads(line)
            counts.append(partitions)
            require(
                t == a["progress_to"] and (not stage or a["stage"] == stages[stage]),
                "bad stage",
            )
            clock.append((stage, t))
            u.append(v)
            if t == 1:
                state = run["frames"][stage]["state"]
                require(
                    v == state["displacement_m"]
                    and points == state["joints"]["points"],
                    "frame mismatch",
                )
    require(
        len(u) == 28 and [k for k, t in clock if t == 1] == list(range(7)), "coverage"
    )
    weights, c = geometry(rows, len(u[0]))
    data = dict(
        c=c,
        weights=weights,
        clock=np.array(clock),
        u=np.array(u),
        counts=np.array(counts),
    )
    with source.open() as f:
        integral, history, errors, _ = replay(
            data, data["u"], (json.loads(line)[3] for line in f)
        )
    require(sha(source) == digest, "history changed")
    with output.open("xb") as f:
        np.savez_compressed(f, **data, integral=integral)
    return dict(
        accepted_sha256=digest,
        stable_sha256=series["stable_sha256"],
        fields_sha256=sha(output),
        native_history=history,
        maximum_absolute_difference=errors,
    )


def compare(folder, report):
    arrays = {}
    for name in CASES:
        path = folder / (name + ".npz")
        row = report["cases"][name]
        require(sha(path) == row["fields_sha256"], "archive mismatch")
        with np.load(path, allow_pickle=False) as f:
            arrays[name] = {k: f[k] for k in f.files}
    base = arrays[COMMON]
    end = base["clock"][:, 1] == 1.0
    require(end.sum() == 7, "endpoints")
    results = {}
    for name, data in arrays.items():
        np.testing.assert_array_equal(data["clock"], base["clock"])
        native, h, _, q = replay(data, data["u"])
        require(
            h == report["cases"][name]["native_history"],
            "partition or status count changed",
        )
        np.testing.assert_allclose(native, data["integral"], rtol=1e-12, atol=1e-16)
        reduced, _, _, _ = replay(data, data["u"], minimum=True)
        results[name] = dict(
            native_recontact=recontact(data, data["u"], native, q),
            minimum_partition_difference_m3=np.linalg.norm(
                native - reduced, axis=1
            ).tolist(),
        )
        if name == COMMON:
            continue
        fixed, history, _, fixed_q = replay(data, base["u"])
        require(
            not any(row[4] for row in history), "insufficient fixed-path partitions"
        )
        a, b, c = base["integral"], fixed, native

        def split(mask):
            p = partition(a[mask], b[mask], c[mask])
            return {
                k: p[k]
                for k in (
                    "quadrature_m3",
                    "equilibrium_response_m3",
                    "total_m3",
                    "cross_m6",
                )
            }

        results[name].update(
            fixed_recontact=recontact(data, base["u"], fixed, fixed_q),
            fixed_history=history,
            frames=split(end),
            return_increments=[
                split(i) for i in np.flatnonzero(base["clock"][:, 0] == 6)
            ],
        )
    return results


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("solver", type=Path)
    cli.add_argument("source", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    require(__debug__, "assertions required")
    args.output.mkdir(parents=True, exist_ok=False)
    digest = sha(args.solver)
    cases = {
        name: collect(args.source / name, name, args.output / (name + ".npz"), digest)
        for name in CASES
    }
    report = {"solver_sha256": digest, "cases": cases}
    report["differences"] = compare(args.output, report)
    with (args.output / "replay.json").open("x", newline="\n") as f:
        print(json.dumps(report, indent=2, allow_nan=False), file=f)
