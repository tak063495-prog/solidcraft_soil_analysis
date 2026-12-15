"""Verify sliding steps from 835 with a directional history bound."""

import argparse
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from chain_balance import (
    ATTO,
    HASHES,
    STRESS,
    WEIGHT_DEPTH,
    Response,
    build,
    compliance,
    digest,
    geometry,
    integers,
    load,
    output,
    predecessors,
    solve,
    sources,
    start,
    write,
)
from direction_bound import (
    END,
    FIRST,
    OUT,
    PREFIX_OUT,
    PROJECT_ARCHIVE,
    PROJECT_END,
    attenuate,
    source,
)
from jump_bounds import enclosure, jumps

PROJECTED = "3ea5355b4f97a2eb7c36fff6b9dbea04329a0c5bde8a8b1c958eae72f2421a92"
DIRECTION = "e3d46319b0817c094e8b015c402264cd5a402786aa7a792019ae8aa58442b3ec"
ANGULAR = "6677a460d559120730d6e917734c85a63884af278f0bc69a72d40d4830a1fc70"


def incoming(total, bound):
    prior = attenuate(total, bound["rate_ppb"])
    if prior.tolist() != bound["incoming"]:
        raise ValueError("different incoming error")
    return prior


def accumulate(row, total, prior):
    new = np.array(row["outgoing"], object) - prior
    if new.shape != (25,) or min(new) < 0:
        raise ValueError("invalid new contribution")
    # Keep the full sum, WITHOUT attenuating contributions a second time.
    row["outgoing"] = (total + new).tolist()
    row["incoming"] = prior.tolist()


def direction_for(step):
    return DIRECTION if step <= END else PROJECTED


def certificate(step):
    if not FIRST <= step <= PROJECT_END:
        raise ValueError("outside the verified directional range")
    if digest(OUT) != DIRECTION:
        raise ValueError("unexpected direction certificate")
    if step <= END:
        return load(OUT)["sides"]
    if digest(PREFIX_OUT) != PROJECTED or digest(output(END)) != PROJECT_ARCHIVE:
        raise ValueError("unexpected directional continuation")
    result = {}
    for side, item in load(PREFIX_OUT)["sides"].items():
        row = item["bounds"][step - END - 1]
        if row["step"] != step:
            raise ValueError("inconsistent prefix")
        result[side] = {"record": item["record"], **row}
    return result


def run(parent, stop, step=FIRST):
    if not FIRST <= step <= PROJECT_END:
        raise ValueError("outside the verified directional range")
    if stop.exists():
        raise InterruptedError("stopped before assembly")
    last = source()
    direction = certificate(step)
    g = geometry()
    k = integers(g.k)
    layout = sources(g, "plus")[3:6]
    with TemporaryDirectory() as folder:
        angular = step > 836
        exe, code = build(Path(folder), angular=angular)
        if angular:
            test = output(836).with_name("angular-836.json")
            if (
                digest(test) != ANGULAR
                or load(test)["reference"] != digest(output(836))
                or load(test)["source"] != code
            ):
                raise ValueError("different angular cross-check")
        elif last["source"] != code:
            raise ValueError("different integrator")
        previous, chain = predecessors(
            step, last["source"], angular=code if angular else None
        )
        if any(
            previous[j].get("direction") != direction_for(j) for j in range(FIRST, step)
        ):
            raise ValueError("incompatible history")
        response = Response(*compliance(g, layout))
        report = {
            "step": step,
            "source": code,
            "prior": chain,
            "direction": direction_for(step),
            "elastic": STRESS,
            "weight_depth": WEIGHT_DEPTH,
            "units": ATTO,
            "sides": {},
        }
        box = None
        depths = (11, 11, 12)
        if step > FIRST:
            box = partial(enclosure, jump=jumps(g, layout, response.verified))
            depths = (10, 11, 12) if angular else (11, 12, 13)
            if angular:
                report["angular"] = ANGULAR
            report["contraction_space"] = "paired_loads"
        for side in HASHES:
            rec, support, total, raw, history, v = start(
                g, side, parent, step, previous, layout
            )
            cert = direction[side]
            if rec != cert["record"]:
                raise ValueError("different load path")
            prior = (
                incoming(total, cert)
                if step in (FIRST, END + 1)
                else attenuate(total, cert["rate_ppb"])
            )
            data = rec, support, prior, raw, history, v
            row = solve(
                g,
                k,
                layout,
                response,
                exe,
                stop,
                data,
                depths,
                contact_box=box,
                extra_step=angular,
            )
            accumulate(row, total, prior)
            if (
                step in (FIRST, END + 1)
                and row["after"]["history_upper"] != cert["directional_upper"]
            ):
                raise ValueError("unexpected carry")
            report["sides"][side] = row
            print(
                step,
                side,
                row["saved"],
                row["after"],
                row["factor_ppb"],
                row["corrected_error_upper"],
                flush=True,
            )
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("--step", type=int, default=FIRST)
    cli.add_argument("--stop", type=Path, required=True)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    dest = output(args.step)
    if dest.exists() and not args.check:
        cli.error("use --check for an existing report")
    write(run(args.parent, args.stop, args.step), dest, args.check)
