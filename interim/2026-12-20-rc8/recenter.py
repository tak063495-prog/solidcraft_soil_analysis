"""Re-evaluate a nearby binary64 displacement without changing a stored endpoint.

Cancel the central residual with the verified sticking operator. Bound
the nonlinear remainder on the segment using the same closed-contact
sector and occupied subcells as the feedback proof.
"""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-16-accuracy"))
from endpoint import c, chain_to, controls
from patch_dump import replay

# isort: split
import patch_moments as pm
import project_center as pc
import sliding_transport as st
from chain_bounds import ATTO, K, up
from transport_response import B, directions


def require(ok):
    if not ok:
        raise ValueError("inconsistent recentering")


def driver(x, y, z, vertices, loss):
    # The pressure sign in controls is the negative normal jump.
    # Output radial and transverse components are perpendicular.
    radial = max(abs(2 * (x * a + y * b) + 3 * B * z) for a, b in vertices)
    tangent = max(abs(x * b - y * a) for a, b in vertices)
    return up(radial, 2 * B) + up(loss * tangent, B * B)


def projected(blocks, support, free, layout, guess, unit):
    diff, pad, scale = pc.jumps(free, layout, (guess, unit, 0))
    depth = pm.DEPTH
    delta, groups = pm.grouped_cells(support, depth)
    load = np.zeros(25, object)
    d = st.d
    _, m = d.basis()[0]
    t = np.stack(blocks, axis=1) * (m * d.BOX.denominator)
    for (face, patch), mask in sorted(groups.items()):
        ids = support.ix[face]
        h, divisor = pm.coefficients(depth, patch)
        q = t[face]
        for level in reversed(range(depth)):
            q = q @ d.split()[(patch // 4**level) % 4].T
        err = m * d.BOX.denominator * 16**depth + 2 * d.UNIT * d.BOX.numerator * abs(
            h
        ).sum(axis=1)
        require(d.local(q, err, project=True) is not None)
        lo, hi = st.sector(q, err)[:2]
        low = 3 * (q[1:, 2] - err).min(axis=1)
        vertices = directions(*st.turn_bounds(q, err, lo, hi, low, hull=True))
        loss = st.rates(q, err, components=True, local=True)[3][-1]
        upper = np.array(
            [driver(*row, vertices, loss) for row in h @ diff[ids]], object
        )
        upper = np.minimum(upper, pc.controls(h, diff[ids], pad[ids]))
        load[ids] += abs(h).T @ pm.occupied(delta, mask) @ upper
    den = 2 * 4**pm.WEIGHT_DEPTH * 16 ** (2 * delta) * pm.DEN * divisor**2 * scale
    return up(K * load, den)


def evaluate(work, base, side):
    previous, head = chain_to(876)
    path = work / f"ep877{side}.json"
    lock = c.load(HERE / "diagnostic.json")["sides"][side]
    require(hashlib.sha256(path.read_bytes()).hexdigest() == lock["sha256"])
    doc = c.load(path)
    require(doc["step"] == 877 and doc["side"] == side and doc["prior"] == head)
    row = doc["sides"][side]
    g = c.geometry()
    free = np.isnan(g.constraint)
    layout = c.sources(g, side)[3:6]
    entry = []
    key, support, _, raw, history, v = c.start(
        g, side, base, 877, previous, layout, entry=entry
    )
    require(key == row["record"])
    u, _ = c.move(v, free, row["correction"])
    proof = []
    rows, radii = replay(
        None,
        history + [controls(u, layout)],
        15,
        20,
        folder=work,
        step=877,
        side=side,
        gram=True,
        compare=True,
        extended=True,
        depth=5,
        witness=proof,
        indices=layout[2],
    )
    baseline = c.sticking(g, c.integers(g.k), layout, u)
    values, unit, error, scale = c.residual(g, baseline, rows, layout, 20)
    radius = min(error, radii[0][1], radii[1][1])
    prior = np.array(row["incoming"], object)
    result = values, unit, radius, scale
    desc = c.tighten(
        c.describe(result, prior), result, free, layout, prior, proof, refine=True
    )
    require(desc["upper"] == row["after"]["upper"] and row["factor_ppb"] < 10**9)
    response = c.Response(*c.compliance(g, layout))
    candidate = u.copy()
    candidate[free] -= response.step(result)
    # Check the exact difference of the actual binary64 fields.
    both, h = c.integers(np.stack([u[free], candidate[free], v[free]]))
    shift = both[0] - both[1]
    change = up(max(abs(both[1] - both[2])) * ATTO, h)
    width = up(max(abs(shift)) * ATTO, h)
    require(
        max(change, row["change_upper"]) + width + row["corrected_error_upper"]
        < c.BOX * ATTO
    )
    matrix, den, _ = response.verified
    corrected = values * (h * den) - (matrix @ shift) * unit
    test = (corrected, unit * h * den, radius, scale)
    delta = projected(
        entry + raw + [controls(v, layout)], support, free, layout, shift, h
    )
    carry = prior + delta
    estimate = c.tighten(
        c.describe(test, carry), test, free, layout, carry, proof, refine=True
    )
    print(side, estimate, flush=True)
    return {
        "side": side,
        "step": 877,
        "prior": head,
        "original": row["after"]["upper"],
        "increment": delta.tolist(),
        "change_upper": change,
        "shift_upper": width,
        "distance_upper": width + row["corrected_error_upper"],
        "field": candidate[free].tolist(),
        "sha256": hashlib.sha256(candidate.astype("<f8").tobytes()).hexdigest(),
        "after": estimate,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("base", type=Path)
    cli.add_argument("side", choices=("plus", "minus"))
    cli.add_argument("--out", type=Path)
    opt = cli.parse_args()
    data = evaluate(opt.work, opt.base, opt.side)
    if opt.out:
        with opt.out.open("x", newline="\n") as fp:
            json.dump(data, fp, indent=2, allow_nan=False)
            fp.write("\n")
    else:
        require(data == c.load(HERE / ("shift-" + opt.side + ".json")))
    require(data["after"]["upper"] <= data["after"]["sum_upper"] < 10**8)
