"""Explain the last rejected Newton trial after a verified 6,400-element prefix."""

import json
import sys
from pathlib import Path

import numpy as np
from advance import Continuation, NoReturn, plane, require
from slope_audit import sha

HERE = Path(__file__).resolve().parent
TRIALS = {
    # Last tested subdivisions from the fixed-strength and reduction runs.
    "back60": (1 / 16777216, 32),
    "rt65k73": (1.338196570271, 36),
}


def parity(perm):
    seen = np.zeros(len(perm), dtype=bool)
    sign = 1
    for i in range(len(perm)):
        if not seen[i]:
            sign *= -1
            while not seen[i]:
                seen[i] = True
                sign *= -1
                i = perm[i]
    return sign


def determinant_sign(lu):
    u = lu.U.diagonal()
    require(np.isfinite(u).all() and np.all(u != 0), "singular tangent")
    return parity(lu.perm_r) * parity(lu.perm_c) * int(np.prod(np.sign(u)))


def contrast(m, old, target, factor):
    # Evaluate the unmodified return map at the final Newton iterate
    # and the shortest rejected line-search step.
    first, second = [
        m.evaluate(v, old, target, factor, True) for v in (m.last_base, m.last_trial)
    ]
    delta = np.linalg.norm(second[3] - first[3], axis=(1, 2))
    j = int(delta.argmax())
    e, q = divmod(j, 3)
    loc = plane.quadrature(2)[0][q] @ m.coords[m.cells[e, :3]]
    D = first[3].copy()
    a = m.stiffness(D)
    b = m.stiffness(second[3])
    # Hold all other points fixed, then replace just the largest change.
    # Matrix determinant lemma on a 3x3 system.
    B = m.B[3 * j : 3 * j + 3]
    small = np.eye(3) + m.w[j, 0] * (second[3][j] - first[3][j]) @ (
        B @ a.solve(B.T.toarray())
    )
    D[j] = second[3][j]
    replaced = m.stiffness(D)
    signs = [determinant_sign(item) for item in (a, b, replaced)]
    # Verify the direction of the Newton correction relative to the
    # active yield face on either side of the same tangent switch.
    strain = (m.B @ m.last_base).reshape(-1, 3)
    t = (old + strain @ plane.CE.T)[j]
    mean, dev, tau, y = plane.BASE @ t
    rad = np.hypot(dev, tau)
    principal = np.array([mean + rad, mean - rad, y])
    require(
        rad > 0 and min(np.diff(np.sort(principal))) > 1e-8,
        "ambiguous principal direction",
    )
    grad = plane.BASE.copy()
    grad[0] += (dev * plane.BASE[1] + tau * plane.BASE[2]) / rad
    grad[1] = 2 * plane.BASE[0] - grad[0]
    grad = grad[[0, 1, 3]]
    s = plane.TAN / np.hypot(plane.TAN, factor)
    df = (1 - s) * grad[principal.argmax()] - (1 + s) * grad[principal.argmin()]
    slopes = [
        float(df @ (plane.CE @ (B @ lu.solve(-first[1])))) for lu in (a, replaced)
    ]
    elastic = [bool(np.array_equal(z[3][j], plane.CE[:3])) for z in (first, second)]
    ratio = float(np.linalg.det(small))
    require(signs[0] * signs[2] * ratio > 0, "different determinant signs")
    return {
        "elastic": elastic,
        "yield_slopes_kpa": slopes,
        "element": e,
        "point": q,
        "xz_m": loc.tolist(),
        "active": [first[4], second[4]],
        "d_tangent_kpa": float(delta[j]),
        "next_kpa": float(np.partition(delta, -2)[-2]),
        "signs": signs,
        "local_det_ratio": ratio,
    }


class Probe(Continuation):
    def __init__(self):
        super().__init__(4, 2)
        self.trace = []
        self.iterations = 0
        self.failure = None

    def stage(self, v, prior, load, F, alpha, tangent):
        require(alpha == 0.0, "exact material only")
        try:
            response = super().stage(v, prior, load, F, alpha, tangent)
        except NoReturn:
            if tangent:
                self.failure = "no_return"
                raise
            self.trace[-1]["trials"].append(None)
            raise
        gap, res, _, bad = response
        require(np.isfinite(gap), "non-finite trial")
        if tangent:
            self.last_base = v.copy()
            force = self.full(res)
            weights = np.sum(force**2, axis=1)
            descending = np.argsort(-weights)
            total = weights.sum()
            self.trace.append(
                {
                    "residual": float(gap),
                    "peak_node": int(descending[0]),
                    "xz_m": self.coords[descending[0]].tolist(),
                    "top_ten_fraction": float(weights[descending[:10]].sum() / total)
                    if total
                    else 0,
                    "invalid_tension": int(bad),
                    "trials": [],
                }
            )
        else:
            self.last_trial = v.copy()
            self.trace[-1]["trials"].append(float(gap))
        return response

    def direction(self, D, res):
        try:
            return super().direction(D, res)
        except NoReturn:
            self.failure = "linear_solve"
            raise


def probe(path, archive, backtracks=12):
    name = path.stem
    value, limit = TRIALS[name]
    expected = archive["paths"][name]
    require(sha(path) == expected["sha256"], "unknown starting history")
    model = Probe()
    model.backtracks = backtracks
    with np.load(path, allow_pickle=False) as data:
        history = data["progress"]
        old = data["stress"]
        last = history[-1]
        previous = history[-2]
        if name == "back60":
            target = float(last[0]) + value
            factor = 1.35
            predictor = (
                (data["u"][-1] - data["u"][-2]) / (last[0] - previous[0]) * value
            )
        else:
            target = 1.0
            factor = value
            predictor = (data["u"][-1] - data["u"][-2]) * (
                (factor - last[5]) / (last[5] - previous[5])
            )
    before = old.copy()
    sol = model.newton(predictor, old, target, factor, [0.0], limit)
    np.testing.assert_array_equal(old, before)
    require(sol is None, "path now extends, verify before updating bounds")
    end = model.trace[-1]
    if model.failure:
        stop = model.failure
    elif len(end["trials"]) == backtracks and all(
        g is None or g >= end["residual"] * (1 - 1e-4 / 2**i)
        for i, g in enumerate(end["trials"])
    ):
        stop = "line_search"
    elif len(model.trace) == limit:
        stop = "iteration_limit"
    elif end["invalid_tension"] and end["residual"] < 7e-10:
        stop = "no_return"
    else:
        stop = "stagnation"
    return {
        "source": expected["sha256"],
        "backtracks": backtracks,
        "trial_load": target,
        "trial_factor": factor,
        "stop": stop,
        "contrast": contrast(model, old, target, factor)
        if stop == "line_search" and end["trials"][-1] is not None
        else None,
        "trace": model.trace,
    }


if __name__ == "__main__":
    root, out = map(Path, sys.argv[1:])
    archive = json.loads((HERE / "data/slope.json").read_bytes())
    report = {}
    for name in TRIALS:
        row = probe(root / (name + ".npz"), archive)
        report[name] = row
        report[name + "_extended"] = probe(root / (name + ".npz"), archive, 28)
        print(name, row["stop"], len(row["trace"]), row["trace"][-1], flush=True)
    with out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
