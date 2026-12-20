"""Recheck the approach to first opening with the step-828 sticking state."""

import argparse
import json
from pathlib import Path

import numpy as np
from fine import HERE, cy

# isort: split
from active_contact import sp
from check_cycle import digest, require


def verify(work, side, weekly):
    state = cy.problem(side, 6)
    g, clock, E, free, h, _w, _, _, fixed, _ = state
    ix = cy.faces(g, side)
    path = work / f"open{side}.npz"
    prev = work / f"fine{side}.npz"
    with np.load(prev) as z:
        baseline = z["u"]
        require(np.all(z["report"][:828, 5] == 73728), "unexpected slip before 829")
    with np.load(path) as z:
        u, rows = z["u"], z["report"]
        require(
            str(z["side"]) == side and int(z["depth"]) == 6 and bool(z["mixed"]),
            "wrong rule",
        )
    require(
        u.shape == (223, 750) and rows.shape == (223, 10) and np.isfinite(u).all(),
        "bad fields",
    )
    np.testing.assert_array_equal(u[:, ~free], fixed[828:1051, ~free])
    start = h @ (E @ baseline[827]).reshape(25, 3)
    tau = start[:, :2] * cy.KT
    require(
        np.all(np.hypot(*start[:, :2].T) <= -cy.RATIO * start[:, 2]), "not sticking"
    )
    maxgap = 0
    for i, (v, row) in enumerate(zip(u, rows, strict=True), 829):
        gap, start, tau, status, parts, slip = cy.replay(
            state, v, start, tau, clock[i - 1], ix
        )
        require(
            gap < 1e-10 and 0 <= row[3] < 1e-10 and abs(gap - row[3]) < 1e-13,
            "unbalanced load",
        )
        require(
            row[0] == i and row[1] == clock[i - 1, 0] and 1 <= row[2] <= 20, "clock"
        )
        require(
            np.array_equal(status, row[4:7]) and max(abs(slip - row[8:])) < 1e-15,
            "state",
        )
        # Only the predictor for 829 starts from zero instead of 828.
        require(i == 829 or parts == row[7], "substeps")
        if i == 829:
            require(status[1] == 294912 and np.max(abs(slip)) == 0, "invalid start")
        maxgap = max(maxgap, gap)
    delta = abs(u - baseline[828:1051]).max(axis=1)
    result = {
        "sha256": digest(path),
        "base": digest(prev),
        "rows": rows.tolist(),
        "delta": delta.tolist(),
        "residual": maxgap,
        "side": side,
    }
    if weekly:
        _, _, values, *_ = sp.chain.sources(g, side)
        name, reference = sp.saved(weekly, side, 6, ix, values, free)
        result.update(
            reference=name, gap_m=abs(u - reference[828:1051]).max(axis=1).tolist()
        )
    print(
        side,
        "d5 to d6",
        max(delta),
        829 + delta.argmax(),
        "at 1048",
        delta[219],
        "residual",
        maxgap,
        flush=True,
    )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("work", type=Path)
    p.add_argument("side", choices=("plus", "minus"))
    p.add_argument("--weekly", type=Path)
    p.add_argument("--save", action="store_true")
    args = p.parse_args()
    result = verify(args.work, args.side, args.weekly)
    path = HERE / f"opening-{args.side}.json"
    if args.save:
        require(args.weekly is not None, "missing reference")
        with path.open("x", newline="\n") as fp:
            json.dump(result, fp, allow_nan=False, separators=(",", ":"))
            fp.write("\n")
    else:
        stored = json.loads(path.read_bytes())
        require(
            all(stored[k] == v for k, v in result.items()), "different opening history"
        )
