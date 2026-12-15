"""Compare two bounds on the history and quadrature terms without repeating an integral."""

import argparse
from fractions import Fraction
from pathlib import Path

import numpy as np
from chain_bounds import history_ratio, up
from direction_balance import (
    ATTO,
    Response,
    attenuate,
    certificate,
    compliance,
    digest,
    geometry,
    integers,
    load,
    output,
    paired_response,
    predecessors,
    prior_files,
    sources,
    start,
)
from patch_moments import operator
from patch_response import paired_load_bound
from slip_contraction import ROUND
from slip_transfer import ceil_root

STEP = 844
# Cells, load radius, maximum old/new bounds, number reduced, scaled norms.
EXPECTED = {
    "plus": (14368, 1649737938, 4128186227, 873736407, 25, 160442524, 31178227),
    "minus": (14368, 1649737938, 4128294548, 873781606, 25, 160446599, 31179805),
}


def compare(parent):
    g = geometry()
    layout = sources(g, "plus")[3:6]
    response = Response(*compliance(g, layout))
    paired = paired_response(g, layout, response.verified)
    f, q = integers(g.load)
    scale = Fraction(f @ f, q * q)
    report = load(output(STEP))
    previous, head = predecessors(
        STEP,
        load(output(836))["source"],
        angular=report["source"],
        replacements=prior_files(STEP),
    )
    if (
        report["step"] != STEP
        or report["prior"] != head
        or head != digest(output(STEP - 1))
    ):
        raise ValueError("wrong reference record")
    for side, expected in EXPECTED.items():
        rec, support, total, _, _, _ = start(g, side, parent, STEP, previous, layout)
        proof = report["sides"][side]
        carry = attenuate(total, certificate(STEP)[side]["rate_ppb"])
        if rec != proof["record"] or carry.tolist() != proof["incoming"]:
            raise ValueError("different history")
        # Use the same conservative ball in both methods. The stored upper
        # radius is relative to the full load norm, in multiples of 1e-18.
        radius = ceil_root(proof["after"]["radius_upper"] ** 2 * scale)
        op, den = operator(support, paired)
        old = support.force(
            up(response.row * radius, ROUND) + response.apply(carry),
            np.isnan(g.constraint),
            *layout[:2],
        )
        new = paired_load_bound(op, den, carry, Fraction(radius, ATTO))
        measured = (
            len(support.cells),
            radius,
            max(old),
            max(new),
            int(sum(new < old)),
            history_ratio(old, scale),
            history_ratio(new, scale),
        )
        if measured != expected:
            raise ValueError((side, measured, expected))
        print(side, *measured, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    compare(cli.parse_args().parent)
