"""Bracket last-step sliding area on a frozen, piecewise Tri6 displacement path.

Specific to the affine Darcy + cyclic shear + hydrostatic reset experiment.
The area enclosure is for exact-real arithmetic on the saved binary64 fields.
It does not bound equilibrium error or the continuum solution.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from restart import attempts, canonical, load, require, sha
from tri6_history import HERE, LAW, WIDTH, geometry, replay
from water import GROUPS

CASES = tuple("combined-" + n for n in GROUPS["combined"])
EDGES = ((0, 1), (1, 2), (2, 0))
PAIRS = ((0, 0), (1, 1), (2, 2), *EDGES)


def down(x):
    return np.nextafter(x, -np.inf)


def up(x):
    return np.nextafter(x, np.inf)


class Box:
    """Array intervals, rounding each arithmetic operation outwards."""

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi

    def __getitem__(self, k):
        return Box(self.lo[k], self.hi[k])

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, b):
        return Box(down(self.lo + b.lo), up(self.hi + b.hi))

    def __sub__(self, b):
        return self + (-b)

    def __mul__(self, b):
        v = self.lo * b.lo, self.lo * b.hi, self.hi * b.lo, self.hi * b.hi
        return Box(down(np.minimum.reduce(v)), up(np.maximum.reduce(v)))

    def scale(self, a):
        require(a > 0, "expected positive factor")
        return Box(down(self.lo * a), up(self.hi * a))

    def sq(self):
        a, b = self.lo * self.lo, self.hi * self.hi
        crosses = (self.lo <= 0) & (self.hi >= 0)
        return Box(np.where(crosses, 0.0, down(np.minimum(a, b))), up(np.maximum(a, b)))

    def inv(self):
        require(np.all(self.lo > 0), "nonpositive denominator")
        return Box(down(1.0 / self.hi), up(1.0 / self.lo))

    def root(self):
        require(np.all(self.lo >= 0), "negative radicand")
        return Box(down(np.sqrt(self.lo)), up(np.sqrt(self.hi)))

    def positive(self):
        return Box(np.maximum(0.0, self.lo), np.maximum(0.0, self.hi))

    def negative(self):
        return Box(np.minimum(0.0, self.lo), np.minimum(0.0, self.hi))


def join(parts, axis=0):
    return Box(
        *(np.stack([getattr(x, k) for x in parts], axis=axis) for k in ("lo", "hi"))
    )


def coefficients(jumps):
    """Convert vertex/midpoint values to degree-two Bernstein coefficients."""
    return join(
        [
            *[jumps[:, i] for i in range(3)],
            *[
                jumps[:, i + 3].scale(2) - (jumps[:, a] + jumps[:, b]).scale(0.5)
                for i, (a, b) in enumerate(EDGES)
            ],
        ],
        axis=1,
    )


def inputs(u, sides):
    require(
        u.shape == (9, 54, 3) and np.isfinite(u).all(), "wrong displacement history"
    )
    require(len(sides) == 2, "expected split square")
    j = join([Box(u[:, b]) - Box(u[:, a]) for a, b in sides])
    jumps = coefficients(Box(j.lo.transpose(0, 2, 1, 3), j.hi.transpose(0, 2, 1, 3)))
    delta = jumps[:, :, 1:] - jumps[:, :, :-1]
    # Every interpolated jump increment lies in the convex hull of its
    # coefficients. Check the frozen subdivision count on the whole face.
    step = delta[:, :, :, 0].sq() + delta[:, :, :, 1].sq() + delta[:, :, :, 2].sq()
    limits = Box(np.array([4.0, 4.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0])).scale(WIDTH).sq()
    require(np.all(step.hi < limits.lo), "partition cannot be extended to the face")
    z = jumps[:, :, :, 2]
    require(
        np.all(z.lo[:, :, :2] > 0) and np.all(z.hi[:, :, 2:] < 0),
        "expected one closure",
    )
    return join([delta[:, :, 1:, k] for k in range(3)] + [z[:, :, 2:]], axis=-1)


def child_indices():
    # Degree-two blossom C(u,v). Each child vertex is a midpoint
    # of two parent vertices (possibly equal).
    matrix = np.array([[0, 3, 5], [3, 1, 4], [5, 4, 2]])
    out = []
    for child in ((0, 3, 5), (3, 1, 4), (5, 4, 2), (3, 4, 5)):
        for i, j in PAIRS:
            out.append([matrix[a, b] for a in PAIRS[child[i]] for b in PAIRS[child[j]]])
    return np.asarray(out).T


INDEX = child_indices()


def subdivide(data):
    def split(v, round_out):
        i, j, k, l = INDEX
        a = round_out(v[:, i] + v[:, j])
        b = round_out(v[:, k] + v[:, l])
        c = round_out(round_out(a + b) * 0.25)
        return c.reshape(-1, 6, *v.shape[2:])

    return Box(split(data.lo, down), split(data.hi, up))


def classify(data):
    # Convex hull property gives simultaneous bounds on the gap z and
    # each jump increment. e denotes shear traction divided by k_t.
    hull = Box(data.lo.min(axis=1), data.hi.max(axis=1))
    x, y, dz, z = [hull[:, :, k] for k in range(4)]
    r = (-z).scale(1.5)
    dr = (-dz).scale(1.5)
    # First crossing from fully open. On the closed fraction, both
    # tangential travel and the yield radius grow linearly from zero.
    # If sliding, its direction is constant over all four substeps.
    length2 = x[:, 0].sq() + y[:, 0].sq()
    require(np.all(length2.lo > dr[:, 0].sq().hi), "unresolved first contact")
    scale = r[:, 0] * length2.root().inv()
    ex = x[:, 0] * scale
    ey = y[:, 0] * scale
    deficit = Box(0.0)
    for k in range(1, 7):
        dx, dy = x[:, k], y[:, k]
        # Use the increment of the squared radius. Subtracting two
        # independent enclosures of the full squared lengths loses
        # most information on the small final hydraulic increments.
        trial = (
            deficit
            + (ex * dx + ey * dy).scale(2)
            + dx.sq()
            + dy.sq()
            - dr[:, k] * (r[:, k - 1] + r[:, k])
        )
        if k == 6:
            break
        # Project e+delta onto the current Coulomb disk. The projected
        # squared norm minus r^2 is exactly min(0,trial).
        factor = (Box(1.0) + trial.positive() * r[:, k].sq().inv()).root().inv()
        ex = (ex + dx) * factor
        ey = (ey + dy) * factor
        deficit = trial.negative()
    require(
        np.all(np.isfinite(trial.lo))
        and np.all(np.isfinite(trial.hi))
        and np.all(trial.lo <= trial.hi),
        "invalid enclosure",
    )
    return trial.lo > 0, trial.hi <= 0


def bracket(u, sides, max_depth):
    require(0 <= max_depth <= 16, "invalid depth")
    active = inputs(u, sides)
    history = []
    inside = outside = 0
    for depth in range(max_depth + 1):
        inside *= 4
        outside *= 4
        rest = []
        for start in range(0, len(active.lo), 512):
            batch = active[start : start + 512]
            if depth:
                batch = subdivide(batch)
            slip, stick = classify(batch)
            inside += int(slip.sum())
            outside += int(stick.sum())
            rest.append(batch[~(slip | stick)])
        active = Box(
            *(np.concatenate([getattr(v, k) for v in rest]) for k in ("lo", "hi"))
        )
        n = 2 * 4**depth
        left = len(active.lo)
        require(inside + outside + left == n, "lost subtriangles")
        history.append(
            {
                "depth": depth,
                "undecided": left,
                "lower_m2": inside / n,
                "upper_m2": (n - outside) / n,
            }
        )
        if not left:
            break
    return history


def collect(folder, name, solver):
    run = load(folder / "stage-results.json")
    series = load(HERE / "water.json")
    row = series["cases"][name]
    require(
        run["complete"] and run["provenance"].pop("solver_binary_sha256") == solver,
        "bad solver identity",
    )
    require(
        hashlib.sha256(canonical(run)).hexdigest() == row["stable_sha256"],
        "observer changed calculation",
    )
    cfg = run["case"]["joint_system"]
    require(
        cfg["maximum_increment_m"] == WIDTH and cfg["joints"][0]["material"] == LAW,
        "wrong law",
    )
    source = folder / "accepted.jsonl"
    steps = [json.loads(line) for line in source.read_bytes().splitlines()]
    accepted = [a for a in attempts(run) if a["accepted"]]
    require(len(steps) == len(accepted) == 36, "missing steps")
    for (stage, t, v, points, _), attempt in zip(steps, accepted, strict=True):
        require(
            t == attempt["progress_to"]
            and (
                stage == 0
                or attempt["stage"] == run["case"]["stages"][stage - 1]["name"]
            ),
            "wrong time",
        )
        if t == 1:
            state = run["frames"][stage]["state"]
            require(
                v == state["displacement_m"] and points == state["joints"]["points"],
                "frame mismatch",
            )
    require(
        [s[:2] for s in steps[-9:]]
        == [[6, 1]] + [[k, j / 4] for k in (7, 8) for j in range(1, 5)],
        "wrong final path",
    )
    layout = run["joint_integration_points"]
    samples = series["affine"]["samples"][name.removeprefix("combined-")]
    faces = series["affine"]["boundary"]["sides"]
    for point, sample in zip(layout, samples, strict=True):
        require(
            [*point["position_m"], point["weight_m2"]] == sample[:4],
            "quadrature changed",
        )
        require(
            [point["nodes_a"], point["nodes_b"]] == faces[point["face_index"]],
            "face ordering changed",
        )
    weights, c = geometry(layout, 54)
    u = np.array([v[2] for v in steps])
    counts = np.array([v[4] for v in steps])
    require(
        np.all(counts[-8:] == np.array([4, 4, 1, 1, 1, 1, 1, 1])[:, None]),
        "nonuniform partitions",
    )
    _, history, errors, _ = replay(
        {"weights": weights, "c": c, "u": u, "counts": counts}, u, (s[3] for s in steps)
    )
    slipped = [pt["status"] == "slip" for pt in steps[-1][3]]
    require(history[-1][-1] == sum(slipped), "sliding point count")
    return {
        "accepted_sha256": sha(source),
        "stable_sha256": row["stable_sha256"],
        "native_errors": errors,
        "native_sliding_points": sum(slipped),
        "sliding_indices": np.flatnonzero(slipped).tolist(),
        "native_area_m2": float(weights[slipped].sum()),
        "displacement_sha256": hashlib.sha256(canonical(u[-9:].tolist())).hexdigest(),
        "u": u[-9:].tolist(),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("observer", type=Path)
    cli.add_argument("folder", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--depth", type=int, default=16)
    args = cli.parse_args()
    digest = sha(args.observer)
    report = {"observer_sha256": digest, "cases": {}}
    sides = load(HERE / "water.json")["affine"]["boundary"]["sides"]
    for name in CASES:
        row = collect(args.folder / name, name, digest)
        row["bounds"] = bracket(np.asarray(row["u"]), sides, args.depth)
        print(name, row["native_area_m2"], row["bounds"][-1], flush=True)
        report["cases"][name] = row
    require(sha(args.observer) == digest, "observer changed")
    with args.output.open("x", newline="\n") as f:
        print(json.dumps(report, allow_nan=False, indent=1), file=f)
