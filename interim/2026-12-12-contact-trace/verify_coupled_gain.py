"""Reconstruct step 849's force operator with and without shared load directions."""

import argparse
from fractions import Fraction
from pathlib import Path

import numpy as np
from chain_bounds import history_ratio
from coupled_gain import coupled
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
from jump_bounds import force_box
from patch_moments import operator
from patch_response import paired_load_bound
from slip_transfer import ceil_root

STEP = 849
EXPECTED = {
    "plus": (21148, 625, 25, 175303216, 169952158, 667294952, 661812763),
    "minus": (21148, 625, 25, 175311405, 169960144, 667294780, 661812570),
}
REFERENCE = "29eff5c4eef7c860bd8e76768e03df7ab717fbf31eeb23e40408e56e0b2c12b6"


def measure(op, den, carry, radius, displacement, center):
    loads = paired_load_bound(op, den, carry, radius)
    first = np.minimum(displacement, center + loads)
    box, rate, _ = force_box(first, op, den)
    return box, rate


def compare(parent, stop):
    if stop.exists():
        raise InterruptedError("stopped before operator comparison")
    if digest(output(STEP)) != REFERENCE:
        raise ValueError("different step 849")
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
    for side in ("plus", "minus"):
        if stop.exists():
            raise InterruptedError("stopped before next load path")
        rec, support, total, _, _, _ = start(g, side, parent, STEP, previous, layout)
        proof = report["sides"][side]
        carry = attenuate(total, certificate(STEP)[side]["rate_ppb"])
        if (
            rec != proof["record"]
            or carry.tolist() != proof["incoming"]
            or len(support.cells) != proof["possible_cells"]
        ):
            raise ValueError("different incoming history")
        # Same upward-rounded load radius in both arms. No new integral.
        radius = Fraction(ceil_root(proof["after"]["radius_upper"] ** 2 * scale), ATTO)
        audit = proof["load_bounds"]
        center = np.array(audit["center"], object)
        displacement = np.array(audit["displacement"], object)

        old, d = operator(support, paired)
        a, qa = measure(old, d, carry, radius, displacement, center)
        if stop.exists():
            raise InterruptedError("stopped before new operator")
        new, e = operator(support, paired, metric=coupled)
        b, qb = measure(new, e, carry, radius, displacement, center)
        if d != e or np.any(new > old) or np.any(new < 0) or np.any(b > a):
            raise ValueError("inconsistent coupled bound")
        measured = (
            len(support.cells),
            int((new < old).sum()),
            int((b < a).sum()),
            history_ratio(a, scale),
            history_ratio(b, scale),
            qa,
            qb,
        )
        if measured != EXPECTED[side]:
            raise ValueError((side, measured, EXPECTED[side]))
        print(side, *measured, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("--stop", type=Path, required=True)
    args = cli.parse_args()
    compare(args.parent, args.stop)
