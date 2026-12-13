"""Attribute changes in the all-node opening reaction test to slip increments."""

import argparse
import json
from pathlib import Path

import numpy as np
from matched_audit import GRID, HERE, LEVELS, SPLIT, audit, read, require, save, sha
from native_opening import setup
from uniform import GROUND, MESH, Fields

# Reactions are in kN. Display squared norm differences in mN².
SCALE = 1e12


def operators(k, c, kn, kt, weight, closed, free):
    """Return the maps from plastic offsets and free residuals to all reactions."""
    coeff = np.column_stack((kt, kt, kn)) * (weight * closed)[:, None]
    h = k + (c * coeff[:, :, None]).reshape(-1, len(k)).T @ c.reshape(-1, len(k))
    lift = np.linalg.solve(h[np.ix_(free, free)].T, h[:, free].T).T
    g = (c[:, :2] * coeff[:, :2, None]).reshape(-1, len(k)).T
    return lift @ g[free] - g, lift


def masks(status):
    """Require the same contact set throughout all comparisons; no reclosure."""
    closed = status[0, 0] != 0
    require(
        np.array_equal(status, np.broadcast_to(status[0, 0], status.shape))
        and closed[0].all()
        and not closed[-1].any()
        and not np.any(~closed[:-1] & closed[1:]),
        "different opening histories or recontact",
    )
    return closed


def weights(r):
    """The signed slope of the quadratic margin between the two paths."""
    first, second = (r[:, :-1] - r[:, 1:]).sum(axis=0)
    return np.stack([first, -first - second, second])


def split_sources(w, offset):
    """Count contributions where observed and where generated, with identical totals."""
    require(
        w.shape == offset.shape and np.isfinite(w).all() and np.isfinite(offset).all(),
        "invalid slip histories",
    )
    observed = w * offset
    backward = np.cumsum(w[:, ::-1], axis=1)[:, ::-1]
    generated = backward * np.diff(offset, axis=1, prepend=0.0)
    require(
        np.allclose(
            observed.sum(axis=1), generated.sum(axis=1), rtol=1e-11, atol=1e-10
        ),
        "inconsistent slip attribution",
    )
    return observed, generated


def summarize(r, p, free, closed, maps):
    """Compare both variants, three levels, all load coordinates, and all DOFs."""
    change = r[1] - r[0]
    offset = (p[1] - p[0]).reshape(3, len(closed), -1)
    w = weights(r) * SCALE
    adj = np.empty_like(offset)
    residual = np.empty(change.shape[:2])
    error = 0.0
    for select, (transfer, lift) in maps:
        free_part = change[:, select][:, :, free] @ lift.T
        predicted = offset[:, select] @ transfer.T + free_part
        error = max(error, float(abs(predicted - change[:, select]).max()))
        adj[:, select] = w[:, select] @ transfer
        residual[:, select] = (w[:, select] * free_part).sum(axis=-1)
    require(error < 1e-9, f"unexplained reaction: {error} kN")
    seen, made = split_sources(adj, offset)
    seen = seen.reshape(*p.shape[1:]).sum(axis=-1)
    made = made.reshape(*p.shape[1:]).sum(axis=-1)
    actual = (w * change).sum(axis=-1)
    require(
        np.allclose(seen.sum(axis=-1) + residual, actual, atol=1e-4, rtol=1e-6)
        and not seen[:, ~closed].any()
        and not made[:, ~closed].any(),
        "unexplained margin",
    )
    margin = (np.diff(r, axis=1) ** 2).sum(axis=(2, 3)) @ np.array([SCALE, -SCALE])
    require(
        np.isclose(actual.sum(), margin[1] - margin[0], rtol=1e-10, atol=1e-10),
        "different direct margin",
    )
    return seen, made, actual, residual, margin, error


def counts(lines):
    """Number of accepted increments ending in each (i-1, i] interval."""
    bins = np.zeros(GRID, dtype=int)
    last = 0.0
    for line in lines:
        stage, position, _ = json.loads(line)
        if stage != SPLIT:
            continue
        index = int(last * GRID)
        require(
            index < GRID and last < position <= (index + 1) / GRID, "skipped sample"
        )
        bins[index] += 1
        last = position
    require(last == 1, "incomplete opening")
    return bins


def analyze(original, root, opening_slip=False):
    histories = {}
    label = "opening_slip" if opening_slip else "matched"
    reference = HERE / ("opening-slip.json" if opening_slip else "matched.json")
    report = audit(original, root, histories=histories, opening_slip=opening_slip)
    require(report == read(reference), "different opening study")
    window = slice(SPLIT * GRID - 1, (SPLIT + 1) * GRID)

    def field(name):
        x = np.stack(
            [
                [histories[n][j].grid(name, GRID)[window] for n in LEVELS]
                for j in range(2)
            ]
        )
        require(
            x.shape[2] == GRID + 1
            and np.isfinite(x).all()
            and np.array_equal(x[0, :, 0], x[1, :, 0]),
            "wrong prefix: " + name,
        )
        return x[:, :, 1:]

    mesh = read(MESH)
    model = Fields(original, GRID, "native").study.prior
    op = model.operators(mesh, read(GROUND), setup(256)[0], "cut")
    s = op.system
    require(
        np.all(s.normal == [0, 0, 1]) and len(s.weight) == 32 and (s.weight > 0).all(),
        "different joint",
    )
    fixed = np.r_[mesh["node_sets"]["top"], mesh["node_sets"]["bottom"]]
    free = np.setdiff1d(np.arange(162), (3 * fixed[:, None] + np.arange(3)).ravel())
    require(
        not np.diff(field("u")[:, :, :, fixed], axis=0).any(),
        "changed boundary displacement",
    )
    for name in (
        "plastic_strain",
        "material_return",
        "equivalent_plastic_strain",
        "plastic_work",
    ):
        require(not field(name).any(), "inelastic column")

    closed = masks(field("contact_status"))
    slip = field("plastic_slip")[..., :2]
    jump = field("jump")[..., :2]
    tau = field("traction")[..., :2]
    expected = ((jump[1] - jump[0]) - (slip[1] - slip[0])) * (closed * s.kt)[..., None]
    traction_error = float(np.max(abs(expected - (tau[1] - tau[0]))))
    require(traction_error < 1e-8, "unexplained shear traction")
    modes, index = np.unique(closed, axis=0, return_inverse=True)
    maps = [
        (index.ravel() == i, operators(op.k, s.c, s.kn, s.kt, s.weight, mask, free))
        for i, mask in enumerate(modes)
    ]
    r = field("reaction").reshape(2, 3, GRID, -1)
    seen, made, actual, residual, margin, err = summarize(r, slip, free, closed, maps)
    metrics = report["changes"]["reaction"]["open"]
    for row, value in zip(("original", label), margin, strict=True):
        x = metrics[row]
        require(
            np.isclose(
                value,
                SCALE * (x["coarse_norm"] ** 2 - x["fine_norm"] ** 2),
                rtol=1e-10,
                atol=1e-10,
            ),
            "different reference margin",
        )

    stop = int(np.flatnonzero(~closed.any(axis=1))[0])
    accepted = {}
    base = read(HERE / "opening-75.json")
    for name, folder, study in (
        ("original", original, base),
        (label, root, report[label]),
    ):
        rows = []
        for n in LEVELS:
            path = folder / str(n) / "dissipation.jsonl"
            with path.open("rb") as f:
                rows.append(counts(f))
            require(
                sha(path) == study["levels"][str(n)]["receipt"]["dissipation.jsonl"],
                "changed step history",
            )
        accepted[name] = np.stack(rows)
    print(label, "margin", margin, "residual", residual.sum(), "error", err)
    print("observed", seen.sum(axis=(0, 2))[:stop])
    print("generated", made.sum(axis=(0, 2))[:stop])
    return {
        "study_sha256": sha(reference),
        "variant": label,
        "levels": list(LEVELS),
        "unit": "mN^2",
        "margin": margin.tolist(),
        "maximum_reaction_error_kn": err,
        "maximum_traction_error_kpa": traction_error,
        "by_level": actual.sum(axis=1).tolist(),
        "free_residual_by_level": residual.sum(axis=1).tolist(),
        "after_separation_by_level": actual[:, stop:].sum(axis=1).tolist(),
        "before_separation": [
            {
                "sample": i + 1,
                "closed": int(row.sum()),
                "accepted": {
                    key: steps[:, i].tolist() for key, steps in accepted.items()
                },
                "observed_by_level": seen[:, i].sum(axis=1).tolist(),
                "generated_by_level": made[:, i].sum(axis=1).tolist(),
                "free_residual_by_level": residual[:, i].tolist(),
            }
            for i, row in enumerate(closed[:stop])
        ],
        "points": [
            {
                "point_zero_based": q,
                "position_m": point["position_m"],
                "first_open_sample": int(np.argmax(~closed[:, q])) + 1,
                "by_level": made[:, :, q].sum(axis=1).tolist(),
                "observed": seen[:, :stop, q].sum(axis=0).tolist(),
                "generated": made[:, :stop, q].sum(axis=0).tolist(),
            }
            for q, point in enumerate(s.points)
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "root", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--opening-slip", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = analyze(args.original, args.root, args.opening_slip)
    if args.check:
        require(result == read(args.output), "different force attribution")
    else:
        save(args.output, result)
