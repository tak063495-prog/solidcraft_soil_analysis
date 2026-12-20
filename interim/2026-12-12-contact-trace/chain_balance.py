"""Certify successive d6 endpoints, separately from the original stored path."""

import argparse
import math
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from chain_bounds import Response, Support, history_ratio, invariant
from contact_travel import coefficients
from face_equilibrium import LIMIT
from first_slip import interval, sticking
from mix_correction import Mixer
from paired_residual import tighten
from slip_balance import (
    ATTO,
    BULK,
    HASHES,
    HERE,
    REFINED,
    STEP,
    STRESS,
    check_layout,
    digest,
    geometry,
    integers,
    load,
    move,
    records,
    sources,
    write,
)
from slip_chain import build, controls, integrate, residual
from slip_contraction import BOX, WEIGHT_DEPTH, compliance, width
from slip_transfer import OUT as TRANSFER
from slip_transfer import PIN

INPUT = "6fc22e0ffdbaf51186867bdd7267d0f308fb23ddc14e96b7b3c7b79ff382cc62"


def output(step):
    return HERE / "contact-travel" / f"chain-{step}.json"


def describe(result, prior):
    values, unit, radius, scale = result
    a = interval(Fraction(values @ values, unit**2) / scale, radius**2 / scale)
    carry = history_ratio(prior, scale)
    lo, hi = max(0, a["lower"] - carry), a["upper"] + carry
    status = (
        "below"
        if hi < ATTO * LIMIT
        else "exceeds"
        if lo > ATTO * LIMIT
        else "unresolved"
    )
    return {**a, "history_upper": carry, "lower": lo, "upper": hi, "status": status}


def overlap(left, right):
    # Compare the nominal enclosures even before adding history uncertainty.
    def nominal(a):
        x, r = a["center_floor"], a["radius_upper"]
        return x - r, x + 1 + r

    a, b = nominal(left)
    c, d = nominal(right)
    if max(a, c) > min(b, d):
        raise ValueError("disjoint integral enclosures")


def start(g, side, parent, step, previous, layout, *, entry=None, reader=records):
    clock, _, u, ids, other, ix, *_ = sources(g, side)
    check_layout(g, ids, other, ix)
    for a, b in zip(layout, (ids, other, ix), strict=True):
        np.testing.assert_array_equal(a, b)
    meta = load(HERE / "duffy-6" / "comparison.json")["sides"][side]
    free = np.isnan(g.constraint)
    record, path, _ = reader(parent, side, 6, meta, ix, u, free)
    first = load(REFINED)["sides"][side]
    transfer = load(TRANSFER)["sides"][side]
    span = clock[STEP - 1 : step]
    if (
        record != transfer["record"]
        or not np.all(span[:, 0] == 1)
        or not np.all(span[:, 2] == 5e-5)
        or first["after"]["status"] != "below"
        or first["corrected_error_upper"] != transfer["old_error_1e-18_m"]
    ):
        raise ValueError("different path or wrong loading")
    support = Support(ix)
    p, d, _ = coefficients(path[STEP - 1], *layout)
    support.include(p, d)
    prior = support.initial(transfer)
    history = []
    raw = []
    if entry is not None:
        entry.append(controls(path[STEP - 2], layout))
    for j in range(STEP, step):
        item = first if j == STEP else previous[j]["sides"][side]
        if j > STEP:
            if (
                item["record"] != record
                or item["possible_cells"] != len(support.cells)
                or item["after"]["status"] != "below"
            ):
                raise ValueError("invalid previous endpoint")
            prior = np.array(item["outgoing"], object)
        current, movement = move(path[j - 1], free, item["correction"])
        if (
            math.ceil(movement * ATTO) != item["change_upper"]
            or item["change_upper"] + item["corrected_error_upper"] > BOX * ATTO
        ):
            raise ValueError("invalid solution range")
        history.append(controls(current, layout))
        raw.append(controls(path[j - 1], layout))
        support.include(*width(path[j - 1], path[j], layout, BOX))
    return record, support, prior, raw, history, path[step - 1]


def solve(
    g,
    k,
    layout,
    response,
    exe,
    stop,
    data,
    depths,
    *,
    contact_box=None,
    extra_step=False,
    seed=None,
    corrections=0,
    integrator=integrate,
    final_update_depth=None,
    separate_loads=False,
    resume_fine=False,
    patch_loads=False,
    update_depths=None,
    accelerate=False,
    gram_loads=False,
    fine_projection=False,
    center_bound=None,
    mixed_force=False,
    reintegrate=False,
    refine_unresolved=False,
    deeper=False,
    fixed_ticks=None,
):
    if fixed_ticks is not None and (
        seed is not None
        or corrections
        or accelerate
        or extra_step
        or update_depths is not None
        or reintegrate
        or deeper
        or resume_fine
        or final_update_depth is not None
    ):
        raise ValueError("a fixed correction cannot be updated")
    if deeper and (
        seed is None
        or not refine_unresolved
        or reintegrate
        or corrections
        or resume_fine
        or accelerate
        or update_depths is not None
        or final_update_depth is not None
        or depths[2] != seed["after"]["depth"]
        or "pilot" not in seed
        or seed["pilot"]["depth"] + 1 != depths[2]
    ):
        raise ValueError("expected fixed candidate with a partial refinement")
    if refine_unresolved and (
        not mixed_force
        or (seed is not None and not deeper)
        or reintegrate
        or depths[2] >= 15
    ):
        raise ValueError("on-demand refinement requires a new mixed candidate")
    if reintegrate and (
        seed is None
        or not mixed_force
        or corrections
        or resume_fine
        or accelerate
        or update_depths is not None
        or final_update_depth is not None
        or depths[2] >= 15
    ):
        raise ValueError("selective integration requires a fixed mixed candidate")
    if mixed_force and not fine_projection:
        raise ValueError("paired residual requires the fine projection")
    if center_bound is not None and not separate_loads:
        raise ValueError("signed center requires separated load terms")
    if fine_projection and not gram_loads:
        raise ValueError("fine projection requires Gram loads")
    if gram_loads and not patch_loads:
        raise ValueError("Gram projection requires patch integration")
    if accelerate and (seed is not None or not extra_step or not update_depths):
        raise ValueError("acceleration requires a fresh correction sequence")
    if update_depths is not None and (
        resume_fine
        or final_update_depth is not None
        or len(update_depths) != corrections
        or any(
            type(d) is not int or not depths[1] <= d <= depths[2] for d in update_depths
        )
        or sorted(update_depths) != list(update_depths)
    ):
        raise ValueError("invalid correction depths")
    if resume_fine and (
        seed is None or corrections != 1 or final_update_depth is not None
    ):
        raise ValueError("expected a single update from a verified fine interval")
    record, support, prior, raw, history, original = data
    free = np.isnan(g.constraint)

    witness = []

    def evaluate(blocks, v, depth, carry, *, compare=False):
        radius = None
        pilot = None
        if stop.exists():
            raise InterruptedError("stopped before next integral")
        base = sticking(g, k, layout, v)
        path = blocks + [controls(v, layout)]
        if patch_loads:
            options = {"gram": True} if gram_loads else {}
            if compare:
                options.update(depth=5, compare=True)
                if mixed_force:
                    options["witness"] = witness
                    if reintegrate or refine_unresolved:

                        def verify(rows, bounds, proof, audit):
                            nonlocal pilot
                            current, result = summarize(
                                base, rows, bounds, depth, carry, compare, proof
                            )
                            if reintegrate:
                                if current != seed["after"]:
                                    raise ValueError("different pilot residual")
                            else:
                                pilot = current, result, proof
                                if current["status"] != "unresolved":
                                    return False
                            updates["selective"] = audit
                            return True

                        options["adaptive"] = verify
            rows, radius = integrator(
                exe, path, depth, depth + 5, indices=layout[2], **options
            )
        else:
            rows = integrator(exe, path, depth, depth + 5)
        if compare and refine_unresolved:
            if pilot is None:
                raise ValueError("missing first evaluation")
            first, first_result, first_proof = pilot
            if first["status"] != "unresolved":
                return first, first_result
            if "selective" not in updates:
                raise ValueError("missing selection")
            if not updates["selective"]["retained"]:
                witness[:] = first_proof
                return first, first_result
            refined, final = summarize(
                base, rows, radius, depth + 1, carry, compare, witness
            )
            overlap(first, refined)
            if refined["upper"] >= first["upper"]:
                updates["discarded_refinement"] = refined
                witness[:] = first_proof
                return first, first_result
            updates["pilot"] = first
            refined.update(pilot_depth=depth, pilot_last=depth + 5)
            return refined, final
        if compare and reintegrate:
            if not updates.get("selective", {}).get("retained"):
                raise ValueError("missing selective improvement")
            depth += 1
        return summarize(base, rows, radius, depth, carry, compare, witness)

    def summarize(base, rows, radius, depth, carry, compare, proof):
        result = residual(g, base, rows, layout, depth + 5)
        if patch_loads:
            previous = describe(result, carry)["radius_upper"]
            values, unit, error, scale = result
            if gram_loads:
                if compare:
                    radius, (fine_component, fine_gram) = radius
                    if not 0 <= fine_gram <= fine_component:
                        raise ValueError("invalid fine Gram bound")
                component, radius = radius
                old = describe((values, unit, min(error, component), scale), carry)[
                    "radius_upper"
                ]
                if not 0 <= radius <= component:
                    raise ValueError("invalid Gram bound")
                if compare:
                    coarse_upper = describe(
                        (values, unit, min(error, radius), scale), carry
                    )["radius_upper"]
                    fine_upper = describe((values, unit, fine_gram, scale), carry)[
                        "radius_upper"
                    ]
                    radius = min(radius, fine_gram)
            result = values, unit, min(error, radius), scale
        desc = describe(result, carry)
        if patch_loads:
            desc["global_radius_upper"] = previous
            if gram_loads:
                desc["patch_radius_upper"] = old
                if compare:
                    desc["gram4_radius_upper"] = coarse_upper
                    desc["gram5_radius_upper"] = fine_upper
                    if mixed_force:
                        desc = tighten(
                            desc, result, free, layout, carry, proof, refine=True
                        )
        desc.update(depth=depth, last=depth + 5, visits=sum(row[0] for row in rows))
        return desc, result

    updates = {}
    mixer = Mixer(math.floor(BOX * ATTO)) if accelerate else None
    if mixer:
        updates["mix_weights"] = mixer.weights

    def advance(ticks, result, depth):
        delta = [-round(float(y) * ATTO) for y in response.step(result)]
        if mixer:
            return mixer.propose(ticks, delta, depth=depth)
        return [a + b for a, b in zip(ticks, delta, strict=True)]

    if fixed_ticks is not None:
        ticks = list(fixed_ticks)
        candidate, change = move(original, free, ticks)
        updates["fixed_correction"] = True
    elif seed is None:
        saved, _ = evaluate(raw, original, depths[0], np.zeros(25, object))
        before, initial = evaluate(history, original, depths[0], prior)
        ticks = advance([0] * int(free.sum()), initial, depths[0])
        candidate, _ = move(original, free, ticks)
        intermediate, result = evaluate(history, candidate, depths[0], prior)
        ticks = advance(ticks, result, depths[0])
        candidate, change = move(original, free, ticks)
        if extra_step:
            updates["second"], result = evaluate(history, candidate, depths[1], prior)
            ticks = advance(ticks, result, depths[1])
            candidate, change = move(original, free, ticks)
    else:
        if (
            seed["record"] != record
            or seed["incoming"] != prior.tolist()
            or seed["possible_cells"] != len(support.cells)
            or seed["after"]["status"] != "unresolved"
            or (corrections < 1 and not (reintegrate or deeper))
        ):
            raise ValueError("incompatible initial candidate")
        saved, before, intermediate = (
            seed[k] for k in ("saved", "before", "intermediate")
        )
        updates["second"] = seed["second"]
        if reintegrate or deeper:
            updates["refinement"] = seed["refinement"]
            updates["mix_weights"] = seed["mix_weights"]
        ticks = seed["correction"]
        candidate, change = move(original, free, ticks)
        if math.ceil(change * ATTO) != seed["change_upper"]:
            raise ValueError("different initial correction")
    if corrections:
        updates["refinement"] = list(seed["refinement"]) if resume_fine else []
        for i in range(corrections):
            level = depths[2] if resume_fine else depths[1]
            if update_depths is not None:
                level = update_depths[i]
            if final_update_depth is not None and i == corrections - 1:
                if not depths[1] < final_update_depth < depths[2]:
                    raise ValueError("unexpected correction depth")
                level = final_update_depth
            desc, result = evaluate(history, candidate, level, prior)
            if (
                seed is not None
                and i == 0
                and desc != seed["after" if resume_fine else "coarse"]
            ):
                raise ValueError("different initial residual")
            updates["refinement"].append(desc)
            ticks = advance(ticks, result, level)
            candidate, change = move(original, free, ticks)
    coarse, _ = evaluate(history, candidate, depths[1], prior)
    if (reintegrate or deeper) and coarse != seed["coarse"]:
        raise ValueError("different coarse replay")
    after, result = evaluate(
        history, candidate, depths[2], prior, compare=fine_projection
    )
    if deeper:
        overlap(seed["after"], after)
    if reintegrate:
        overlap(seed["after"], after)
        after.update(pilot_depth=depths[2], pilot_last=depths[2] + 5)
    if "pilot" in updates:
        overlap(coarse, updates["pilot"])
    overlap(coarse, after)
    if center_bound is not None:
        center, loads, signed = response.signed_defect(result)
    else:
        center, loads = response.defect_parts(result)
    base = center + loads + response.apply(prior)
    if separate_loads:
        if contact_box is None:
            raise ValueError("paired loads require a contact bound")
        terms = {"center": center, "radius": result[2], "prior": prior}
        if mixed_force:
            terms["quadrature"] = witness[0]
        if center_bound is not None:
            terms["projected"] = center_bound(support, free, layout, signed)
        audit = {}
        updates["load_bounds"] = audit
        e, extra, factor, count = contact_box(
            base, response, support, free, layout, terms=terms, audit=audit
        )
    elif contact_box is None:
        e, extra, factor, count = invariant(
            base, response, lambda box: support.force(box, free, *layout[:2])
        )
    else:
        e, extra, factor, count = contact_box(base, response, support, free, layout)
    upper = math.ceil(change * ATTO)
    if upper + max(e) > BOX * ATTO:
        raise ValueError("outside the certified neighborhood")
    return {
        "record": record,
        "possible_cells": len(support.cells),
        **(
            {"saved": saved, "before": before, "intermediate": intermediate}
            if fixed_ticks is None
            else {}
        ),
        **updates,
        "coarse": coarse,
        "after": after,
        "factor_ppb": factor,
        "iterations": count,
        "defect_upper": max(base),
        "change_upper": upper,
        "corrected_error_upper": max(e),
        "initial_error_range": [
            max(0, math.floor(change * ATTO) - max(e)),
            upper + max(e),
        ],
        "outgoing": (prior + extra).tolist(),
        "correction": ticks,
    }


# The extended source contains the old angular projection and a checked
# degree-eight residual test. The initial 32-step archive keeps its own hash.
EXTENDED = "72bd63323891da9be0c0d73442bc0179fd5a15c2aa0d260acf82c863e3262920"


def predecessors(step, source, *, angular=None, replacements=None):
    previous = {}
    chain = INPUT
    for j in range(STEP + 1, step):
        p = (replacements or {}).get(j, output(j))
        item = load(p)
        if (
            item["step"] != j
            or item["prior"] != chain
            or item["source"]
            != (EXTENDED if j >= 862 else angular if j > 836 and angular else source)
            or (j >= 862 and item["executor"] != EXTENDED)
            or item["elastic"] != STRESS
            or item["weight_depth"] != WEIGHT_DEPTH
        ):
            raise ValueError("wrong certificate sequence")
        previous[j] = item
        chain = digest(p)
    return previous, chain


def run(parent, stop, step, depths):
    if not (STEP < step < STEP + 32 and 0 <= depths[0] < depths[1] < depths[2] <= 15):
        raise ValueError("unsupported increment or integration depths")
    if digest(REFINED) != PIN or digest(TRANSFER) != INPUT or digest(BULK) != STRESS:
        raise ValueError("different archives")
    if stop.exists():
        raise InterruptedError("stopped before assembly")
    g = geometry()
    k = integers(g.k)
    layout = sources(g, "plus")[3:6]
    with TemporaryDirectory() as tmp:
        exe, source = build(Path(tmp))
        previous, chain = predecessors(step, source)
        response = Response(*compliance(g, layout))
        report = {
            "step": step,
            "source": source,
            "prior": chain,
            "elastic": STRESS,
            "weight_depth": WEIGHT_DEPTH,
            "units": ATTO,
            "sides": {},
        }
        for side in HASHES:
            data = start(g, side, parent, step, previous, layout)
            row = solve(g, k, layout, response, exe, stop, data, depths)
            print(
                step,
                side,
                row["possible_cells"],
                row["saved"],
                row["before"],
                row["after"],
                row["factor_ppb"],
                row["change_upper"],
                row["corrected_error_upper"],
                flush=True,
            )
            report["sides"][side] = row
        return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("parent", type=Path)
    cli.add_argument("step", type=int)
    cli.add_argument("--stop", type=Path, required=True)
    cli.add_argument("--depths", type=int, nargs=3, default=[10, 11, 12])
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    path = output(args.step)
    if path.exists() and not args.check:
        cli.error("use --check for an existing certificate")
    write(run(args.parent, args.stop, args.step, args.depths), path, args.check)
