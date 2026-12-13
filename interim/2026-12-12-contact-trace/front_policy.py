"""Compare four coarse-state refinement rules against a full, history-preserving split."""

import argparse
from pathlib import Path

import numpy as np
from duffy_front import REGIONS, details, inputs, kernel, verify
from duffy_pair import accepted
from normal_opening import FACES
from pressure_report import HASHES, HERE, NAMES, TOL, digest, load, peak, write
from spatial import quadrature
from tangent_path import fields, tangential
from traction_replay import balance_inputs, geometry, sources

RULES = ("mixed", "adjacent", "carry", "static")


def regions(depth=5):
    """Stack the four child blocks in the same order as traction_rule.grid_rule."""
    tri = np.eye(3)[None]
    for _ in range(depth):
        a, b, c = tri.transpose(1, 0, 2)
        d, e, f = (a + b) / 2, (b + c) / 2, (c + a) / 2
        tri = np.concatenate(
            [
                np.stack(row, axis=1)
                for row in ((a, d, f), (d, b, e), (f, e, c), (d, e, f))
            ]
        )
    return np.vstack([tri @ v for v in FACES])


def check_layout(folder, nodes):
    weights, points, _ = quadrature(6)
    for depth in (5, 6):
        cells = regions(depth)
        q = np.fromfile(folder / str(depth) / "grid.bin", dtype="<f8").reshape(
            len(cells), 36, 26
        )
        np.testing.assert_allclose(
            q[:, :, 1:] @ nodes, points @ cells, rtol=0, atol=2e-14
        )
        np.testing.assert_array_equal(
            q[:, :, 0], np.broadcast_to(weights / len(cells), q.shape[:2])
        )
    # The point rows for one parent span four separate blocks within each face.
    child = (
        cells.reshape(2, 4, -1, 3, 2).transpose(0, 2, 1, 3, 4).reshape(REGIONS, 4, 3, 2)
    )
    np.testing.assert_allclose(
        child.mean(axis=(1, 2)), regions().mean(axis=1), atol=2e-15, rtol=0
    )


def states(counts, n):
    opened, slide = counts[:, :, 0], counts[:, :, 1]
    if (
        not np.issubdtype(counts.dtype, np.integer)
        or counts.min() < 0
        or np.any(counts.sum(axis=2) > n)
    ):
        raise ValueError("invalid contact counts")
    return (
        (opened > 0).astype("u1") + 2 * (opened + slide < n) + 4 * (slide > 0)
    ).astype("u1")


def neighbours(tri, tags):
    if len(tri) != len(tags):
        raise ValueError("cell count mismatch")
    _, vertices = np.unique(tri.reshape(-1, 2), axis=0, return_inverse=True)
    vertices = vertices.reshape(len(tri), 3)
    mask = np.zeros((int(vertices.max()) + 1, tags.shape[1]), dtype="u1")
    for row, values in zip(vertices, tags, strict=True):
        mask[row] |= values
    return mask[vertices[:, 0]] | mask[vertices[:, 1]] | mask[vertices[:, 2]]


def mixed(tags):
    return (tags & (tags - 1)) != 0


def policies(tri, coarse):
    star = neighbours(tri, coarse)
    active = mixed(star)
    memory = active.copy()
    for i in range(1, star.shape[1]):
        memory[:, i] |= memory[:, i - 1] & (star[:, i] != 1)
    return dict(
        zip(
            RULES,
            (
                mixed(coarse),
                active,
                memory,
                np.broadcast_to(active.any(axis=1)[:, None], active.shape),
            ),
            strict=True,
        )
    )


def counts_and_bounds(norm, scale, selected):
    count = selected.sum(axis=0)
    # Count contributions to the integral, independent of the work to build the indicator.
    bound = np.sqrt(2) * np.sum(norm, axis=0, where=~selected) / scale
    return count, bound


def summarize(count, bound, indices):
    s = count[indices]
    return {
        "mean_regions": float(s.mean()),
        "max_regions": int(s.max()),
        "mean_points": float((36 * REGIONS + 108 * s).mean()),
        "peak_omitted": peak(bound, indices),
        "at_or_above": int(np.count_nonzero(bound[indices] >= TOL)),
    }


def focus(data, index, selected, delta, scale):
    row = data[:, index]
    norm = row["norm"]
    weights = row["dot"] / float(delta @ delta)
    out = {}
    for name, mask in selected.items():
        ix = mask[:, index]
        out[name] = {
            "chosen": int(ix.sum()),
            "share": float(weights[ix].sum()),
            "omitted": float(np.sqrt(2) * norm[~ix].sum() / scale),
        }
    counts = row["counts"]
    return {
        "step": index + 1,
        "rules": out,
        "largest": [
            {
                "region": int(i),
                "coarse_open_slide": counts[i, :2].tolist(),
                "fine_open_slide": counts[i, 2:].tolist(),
                "norm_kn": float(norm[i]),
                "share": float(weights[i]),
            }
            for i in np.argsort(-norm, kind="stable")[:8]
        ],
    }


def trace(solved, pairs, work, side):
    files = work / side
    src = pairs / side
    record = inputs(src, side)
    meta = load(files / "audit.json")
    if (
        meta["side"] != side
        or meta["inputs"] != record
        or (files / "front.rs").read_bytes() != kernel()[1]
        or meta["source"] != digest(files / "front.rs")
    ):
        raise ValueError("wrong region replay")
    audit = verify(src, files)
    if any(meta[k] != v for k, v in audit.items()) or meta["binary"] != digest(
        files / "front.exe"
    ):
        raise ValueError("changed region fields")
    g = geometry()
    clock, _, _, ids, other, ix, *_ = sources(g, side)
    hist = accepted(solved, side, ix, 5)
    case = load(HERE / f"duffy-pair-{side}.json")
    if digest(solved / side / "record.json") != case["records"]["5"]:
        raise ValueError("changed equilibrium path")
    check_layout(src, g.nodes[ids, :2])
    before, _, scale = balance_inputs(g, clock, hist["u"], ids, other)
    force = []
    ratios = []
    for d in ("5", "6"):
        entry = case["grids"][d]
        f, *_ = fields(src / d / "right.bin", entry["rule"]["points"])
        r = tangential(f, before, scale)
        ref = entry["comparisons"]["all"]["right"]
        if (
            peak(r, np.arange(len(r))) != ref["peak"]
            or np.count_nonzero(r >= TOL) != ref["over"]
        ):
            raise ValueError("could not reproduce original tangential residual")
        force.append(f.reshape(-1, 50))
        ratios.append(r)
    return details(files), clock, scale, force[1] - force[0], ratios


def minimum_count(norm, scale):
    """Smallest number selected by an oracle with this particular sum bound."""
    order = np.sort(norm, axis=0)
    np.cumsum(order, axis=0, out=order)
    return np.count_nonzero(np.sqrt(2) * order / scale >= TOL, axis=0)


def breakdown(coarse, fine, norm, scale, index):
    groups = {
        "open_boundary": mixed(coarse) & ((coarse & 1) != 0),
        "stick_slide": coarse == 6,
        "fine_only": ~mixed(coarse) & mixed(fine),
        "uniform_changed": ~mixed(coarse) & ~mixed(fine) & (coarse != fine),
        "same_uniform": ~mixed(coarse) & (coarse == fine),
    }
    if not np.all(sum(m.astype(int) for m in groups.values()) == 1):
        raise ValueError("overlapping states")
    out = {}
    for label, mask in groups.items():
        count = mask.sum(axis=0)
        size = np.sqrt(2) * np.sum(norm, axis=0, where=mask) / scale
        out[label] = {
            "occurrences": int(count.sum()),
            "peak": peak(size, np.arange(len(scale))),
            "focus_count": int(count[index]),
            "focus_size": float(size[index]),
        }
    return out


def analyze(data, clock, scale, delta, ratios):
    tags = states(data["counts"][:, :, :2], 36)
    fine = states(data["counts"][:, :, 2:], 144)
    selected = policies(regions(), tags)
    norm = data["norm"]
    total = np.sqrt(2) * norm.sum(axis=0) / scale
    effect = np.sqrt(2) * np.linalg.norm(delta, axis=1) / scale
    # Both faces and 50 components, each checked to 2e-10 kN in verify().
    if np.any(effect > total + np.sqrt(2 * delta.shape[1]) * 2e-10 / scale):
        raise ValueError("triangle inequality failed")
    groups = {
        "all": np.arange(len(clock)),
        "anchors": np.flatnonzero((clock[:, 1] * 64) % 1 == 0),
        **{name: np.flatnonzero(clock[:, 0] == j) for j, name in enumerate(NAMES)},
    }
    if len(groups["anchors"]) != 448 or not np.array_equal(
        np.concatenate([groups[k] for k in NAMES]), groups["all"]
    ):
        raise ValueError("wrong sample grid")
    index = int(np.argmax(ratios[1]))
    count = minimum_count(norm, scale)
    rules = {
        key: counts_and_bounds(norm, scale, mask) for key, mask in selected.items()
    }
    out = {}
    for name, indices in groups.items():
        out[name] = {
            "steps": len(indices),
            "peak_difference": peak(effect, indices),
            "peak_sum": peak(total, indices),
            "oracle_mean": float(count[indices].mean()),
            "oracle_peak": int(count[indices].max()),
            "rules": {k: summarize(*v, indices) for k, v in rules.items()},
        }
    return {
        "fixed_path": 5,
        "depths": [5, 6],
        "threshold": TOL,
        "full_history_relative_upper": None,
        "peak_residuals": [peak(r, groups["all"]) for r in ratios],
        "at_fine_peak": focus(data, index, selected, delta[index], scale[index]),
        "by_state": breakdown(tags, fine, norm, scale, index),
        "groups": out,
    }


def run(solved, pairs, work, output, side, check):
    data, clock, scale, delta, ratios = trace(solved, pairs, work, side)
    result = analyze(data, clock, scale, delta, ratios)
    audit = work / side / "audit.json"
    result.update(side=side, audit=digest(audit))
    if not check:
        output.mkdir(exist_ok=True, parents=True)
    write(load(audit), output / f"audit-{side}.json", check)
    write(result, output / f"policy-{side}.json", check)
    print(side, result["at_fine_peak"]["step"], result["groups"]["all"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("solved", "pairs", "work", "output"):
        cli.add_argument(key, type=Path)
    cli.add_argument("side", choices=HASHES)
    cli.add_argument("--check", action="store_true")
    run(**vars(cli.parse_args()))
