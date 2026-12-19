"""Verify sliding steps from 835 with a directional history bound."""

import argparse
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory

import branch_integral
import coupled_gain
import fast_chain
import numpy as np
import patch_moments
import patch_response
import project_center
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
from jump_bounds import enclosure, jumps, paired_response
from slip_chain import integrate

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
    if step >= 862:
        from feedback_857 import records

        return records(step)[1]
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


RAW_841 = "28935a1527f72c31f2fbd15d665e359f4cd0c8cb9c5a1988874b56bfe8ef7b3a"
REFINED_841 = output(841).with_name("refined-841.json")
RAW_846 = "47a87cf45966c5737a5e9aab9d27bd1ba5d0828edcde9408d760b798d07877cf"
REFINED_846 = output(846).with_name("refined-846.json")
REFINED_846_HASH = "2d23e18183ac032410baf24973ffbcd52bce916ed6704d63550c7f477b212905"
RAW_852 = "4ebf8a28338525e05fbdf4496c88a9acebc19e42f69abb7c8b4ff673ff86ea0c"
REFINED_852 = output(852).with_name("refined-852.json")
REFINED_852_HASH = "38d5a6d172fd2d2182f2db08224136d4ef0046a69c5cc34550be5a552d1af261"
RAW_854 = "137ebe547eefd1d4522d47abea2f505bea57a25bf44b33958fb34e915eeb2bbd"
REFINED_854 = output(854).with_name("refined-854.json")
REFINED_854_HASH = "3651d457185b1e3d3123fb56b079a6326f2070bc5c1c2213cde837da1fadc492"
RAW_856 = "b7a1b6a6768b44f2034a2e9e2ebe01afe299df43a4e84e1da88a78f462aa19f9"
REFINED_856 = output(856).with_name("refined-856.json")
REFINED_856_HASH = "4ae8a022af8821548375d6747425feca1f812ff4254ac1c4b46fa9937b81a6ad"
RAW_857 = "12d6895e747e328cf51fdc94875a2d4909a459388d781b19ef081f602261ee8e"
REFINED_857 = output(857).with_name("refined-857.json")
REFINED_857_HASH = "8619fdf7c566a1d5b4e52dca460eb57333cb757230165cb2f4f2aeaf723b0b99"
FIXED_858 = output(858).with_name("fixed-858.json")
FIXED_858_HASH = "7e7de51e98048e37775f6feae561123656a7fa4f32a49cfb21bab087ce1de03b"
FIXED_859 = output(859).with_name("fixed-859.json")
FIXED_859_HASH = "513692a9a978a75ef93c8b1f2865a9471eae449dea32fd23c1ebccad3c8d8d14"
FIXED_860 = output(860).with_name("fixed-860.json")
FIXED_860_HASH = "c1ac1acab5f89efc074c8598a536f64cda21b6cd04145124254d56196b91e909"
FIXED_873 = output(873).with_name("fixed-873.json")
FIXED_873_HASH = "d2ce4b540f5ac1c3e71419824cb019fa4b3164876c28a74ad4c61d475163c3d2"
FIXED_872 = output(872).with_name("fixed-872.json")
FIXED_872_HASH = "1aa652c068b9aa137c461292106b1d65485525593209d8337d284527e97ed899"
FIXED_871 = output(871).with_name("fixed-871.json")
FIXED_871_HASH = "f3972923498759d738e20f69abff852ffd6b21b68b0193e3287eedb0fe9b2973"
FIXED_870 = output(870).with_name("fixed-870.json")
FIXED_870_HASH = "f8444c49586513c0052b6c98f29aebe99941bd1fbe322555b6ec94521cdad892"
FIXED_869 = output(869).with_name("fixed-869.json")
FIXED_869_HASH = "1d48af6f8e6d73040b6c2c4ca7a35738260880f8b87a78698b9b3b248dc64586"
FIXED_868 = output(868).with_name("fixed-868.json")
FIXED_868_HASH = "5c39b8d2b5d9e6737716aeb43da12a356317d5777fa7a1e53273205019cb58ea"
FIXED_867 = output(867).with_name("fixed-867.json")
FIXED_867_HASH = "dcd0ac91b7cb7849919f8a856c688d2f88e2bfdc9d5c33334f823054bad32a5a"
FIXED_866 = output(866).with_name("fixed-866.json")
FIXED_866_HASH = "fec2c0e641fc7cf8194d098fa295f16b02919b000f38db0eb9286d05e46910c3"
FIXED_865 = output(865).with_name("fixed-865.json")
FIXED_865_HASH = "3be6ea28623bf28616e2ba5fc8571798f1f1e81925654a3710905e06b18f3664"
FIXED_864 = output(864).with_name("fixed-864.json")
FIXED_864_HASH = "9b19623590e1a884e9a256f5584bcd7fc67be25841098cd9ebb7cf4e640904b8"
FIXED_863 = output(863).with_name("fixed-863.json")
FIXED_863_HASH = "60210a0df3bfeef313b85f34d74f395177cdc934534a8519ac4fe4f9f94142bc"
FIXED_862 = output(862).with_name("fixed-862.json")
FIXED_862_HASH = "7618b3515e8066027d243a6618466f4d8eba58bb1d382003e1f00025256ddaf4"
FIXED_861 = output(861).with_name("fixed-861.json")
FIXED_861_HASH = "6f801a939fa6db2315f72217ed363eb3514bf7684c2269fdb37a1d9bf94995b0"
RESTARTS = {
    857: (RAW_857, REFINED_857),
    841: (RAW_841, REFINED_841),
    846: (RAW_846, REFINED_846),
    852: (RAW_852, REFINED_852),
}


def refinement(step):
    if step not in RESTARTS or digest(output(step)) != RESTARTS[step][0]:
        raise ValueError("expected verified original increment")
    return load(output(step))


REFINED_HASH = "91b9cafee4362185e44f121af55ca5866b8029414ccb8f17bc3b5974e7556fd3"


def prior_files(step):
    if step <= 841:
        return {}
    refinement(841)
    if digest(REFINED_841) != REFINED_HASH:
        raise ValueError("unverified refined extension")
    if step > 846:
        refinement(846)
        if digest(REFINED_846) != REFINED_846_HASH:
            raise ValueError("unverified refinement at 846")
        if step > 852:
            refinement(852)
            if digest(REFINED_852) != REFINED_852_HASH:
                raise ValueError("unverified refinement at 852")
            verified = {841: REFINED_841, 846: REFINED_846, 852: REFINED_852}
            if step > 854:
                if (
                    digest(output(854)) != RAW_854
                    or digest(REFINED_854) != REFINED_854_HASH
                ):
                    raise ValueError("unverified history transport at 854")
                verified[854] = REFINED_854
            if step > 856:
                if (
                    digest(output(856)) != RAW_856
                    or digest(REFINED_856) != REFINED_856_HASH
                ):
                    raise ValueError("unverified response transport at 856")
                verified[856] = REFINED_856
            if step > 857:
                refinement(857)
                if digest(REFINED_857) != REFINED_857_HASH:
                    raise ValueError("unverified contact force at 857")
                verified[857] = REFINED_857
            if step > 858:
                if digest(FIXED_858) != FIXED_858_HASH:
                    raise ValueError("unverified contact force at 858")
                verified[858] = FIXED_858
            if step > 859:
                if digest(FIXED_859) != FIXED_859_HASH:
                    raise ValueError("unverified contact force at 859")
                verified[859] = FIXED_859
            if step > 860:
                if digest(FIXED_860) != FIXED_860_HASH:
                    raise ValueError("unverified contact force at 860")
                verified[860] = FIXED_860
            if step > 861:
                if digest(FIXED_861) != FIXED_861_HASH:
                    raise ValueError("unverified contact force at 861")
                verified[861] = FIXED_861
            if step > 862:
                if digest(FIXED_862) != FIXED_862_HASH:
                    raise ValueError("unverified contact force at 862")
                verified[862] = FIXED_862
            if step > 863:
                if digest(FIXED_863) != FIXED_863_HASH:
                    raise ValueError("unverified contact force at 863")
                verified[863] = FIXED_863
            if step > 864:
                if digest(FIXED_864) != FIXED_864_HASH:
                    raise ValueError("unverified contact force at 864")
                verified[864] = FIXED_864
            if step > 865:
                if digest(FIXED_865) != FIXED_865_HASH:
                    raise ValueError("unverified contact force at 865")
                verified[865] = FIXED_865
            if step > 866:
                if digest(FIXED_866) != FIXED_866_HASH:
                    raise ValueError("unverified contact force at 866")
                verified[866] = FIXED_866
            if step > 867:
                if digest(FIXED_867) != FIXED_867_HASH:
                    raise ValueError("unverified contact force at 867")
                verified[867] = FIXED_867
            if step > 868:
                if digest(FIXED_868) != FIXED_868_HASH:
                    raise ValueError("unverified contact force at 868")
                verified[868] = FIXED_868
            if step > 869:
                if digest(FIXED_869) != FIXED_869_HASH:
                    raise ValueError("unverified contact force at 869")
                verified[869] = FIXED_869
            if step > 870:
                if digest(FIXED_870) != FIXED_870_HASH:
                    raise ValueError("unverified contact force at 870")
                verified[870] = FIXED_870
            if step > 871:
                if digest(FIXED_871) != FIXED_871_HASH:
                    raise ValueError("unverified contact force at 871")
                verified[871] = FIXED_871
            if step > 872:
                if digest(FIXED_872) != FIXED_872_HASH:
                    raise ValueError("unverified contact force at 872")
                verified[872] = FIXED_872
            if step > 873:
                if digest(FIXED_873) != FIXED_873_HASH:
                    raise ValueError("unverified contact force at 873")
                verified[873] = FIXED_873
            return verified
        return {841: REFINED_841, 846: REFINED_846}
    return {841: REFINED_841}


def selective_report(seed, report, executor):
    if (
        {**seed, "sides": {}} != report
        or report["step"] != 852
        or report["source"] != fast_chain.REFERENCE
        or executor != fast_chain.EXECUTOR
        or set(seed["sides"]) != set(HASHES)
        or any(r["after"]["status"] != "unresolved" for r in seed["sides"].values())
    ):
        raise ValueError("different selective baseline")
    return {
        **report,
        "executor": executor,
        "reference": RAW_852,
        "additional_integration": "two_thirds_per_visit",
    }


def checked_transport(parent, step, chain):
    if step <= 854:
        return None
    from sliding_transport import transport

    proof = transport(parent, step)
    if proof["step"] != step or proof["prior"] != chain:
        raise ValueError("different transport history")
    if step in range(857, 875):
        from feedback_857 import verified

        return verified(proof, step)
    return proof["sides"]


def apply_transport(proof, side, prior):
    if proof is None:
        return prior
    audit = proof[side]
    tight = np.asarray(audit["incoming"], object)
    if (
        audit["old_incoming"] != prior.tolist()
        or tight.shape != (25,)
        or min(tight) < 0
        or np.any(tight > prior)
    ):
        raise ValueError("different transport envelope")
    return tight


def run(parent, stop, step=FIRST, *, refine=False, workers=1):
    if not FIRST <= step <= PROJECT_END:
        raise ValueError("outside the verified directional range")
    if stop.exists():
        raise InterruptedError("stopped before assembly")
    seed = refinement(step) if refine else None
    last = source()
    direction = certificate(step)
    g = geometry()
    k = integers(g.k)
    layout = sources(g, "plus")[3:6]
    with TemporaryDirectory() as folder:
        angular = step > 836
        reintegrate = refine and step == 852
        deeper = refine and step == 857
        if reintegrate or step > 852:
            # Keep the reference algorithm and the specialized source separately.
            exe, executor = fast_chain.build_fast(Path(folder))
            code = fast_chain.REFERENCE
        else:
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
            step,
            last["source"],
            angular=code if angular else None,
            replacements=prior_files(step),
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
        if seed is not None and step == 841:
            if any(seed[k] != v for k, v in report.items() if k != "sides"):
                raise ValueError("different baseline metadata")
            report["reference"] = RAW_841
        if refine or step > 841:
            report["contraction_space"] = "signed_patches"
            report["patch_depth"] = patch_response.DEPTH
            if step > 842:
                report["patch_area"] = "occupied_products"
            if step >= 846:
                report["initial_loads"] = "paired_ball"
            area_operator = (
                patch_moments.operator if step > 842 else patch_response.operator
            )
            if step >= 851:
                report["jump_gain"] = "common_incident_direction"
                report["center_jump"] = "signed_control"
                area_operator = partial(
                    patch_moments.operator, metric=coupled_gain.coupled
                )
            box = partial(
                patch_response.enclosure,
                paired=paired_response(g, layout, response.verified),
                area_operator=area_operator,
            )
        if step > 841:
            depths = (10, 11, 13)
        resume_fine = refine and step == 846
        if resume_fine:
            if {**seed, "sides": {}} != report:
                raise ValueError("different fine baseline metadata")
            report["reference"] = RAW_846
        updates = (11, 11, 11, 12, 13) if step >= 847 else None
        if updates:
            report["quadrature_bound"] = "paired_patches"
        if step >= 848:
            report["correction_method"] = "anderson_1_same_depth"
        if step >= 849:
            report["patch_projection"] = "gram_product"
        if step >= 850:
            report["final_projection_depths"] = [4, 5]
        if step >= 852:
            report["residual_bound"] = "paired_cross_terms"
            report["quadrature_response"] = "split_paired_loads"
        if reintegrate:
            report = selective_report(seed, report, executor)
        elif step > 852:
            report["executor"] = executor
            report["additional_integration"] = "if_unresolved_two_thirds_per_visit"
        method = (
            integrate
            if workers == 1 and not updates
            else partial(branch_integral.integrate, stop=stop, workers=workers)
        )
        transported = checked_transport(parent, step, chain)
        if transported is not None:
            report["history_check"] = (
                "projected_feedback"
                if step in (857, 858, 859, 860, 861)
                else "stepwise_sector_product"
            )
        if deeper:
            if {**seed, "sides": {}} != report or any(
                item["after"]["status"] != "unresolved"
                for item in seed["sides"].values()
            ):
                raise ValueError("unexpected fixed endpoint")
            report["reference"] = RESTARTS[step][0]
            report["additional_integration"] = (
                "full_14_then_if_unresolved_two_thirds_per_visit"
            )
            depths = (10, 11, 14)
        for side in HASHES:
            entry = [] if step in (858, 859, 860, 861) else None
            rec, support, total, raw, history, v = start(
                g, side, parent, step, previous, layout, entry=entry
            )
            if entry is not None:
                from slip_chain import controls
                from transport_response import endpoint_operator

                report["jump_gain"] = "radial_and_transverse_endpoint"
                operator = partial(
                    endpoint_operator,
                    blocks=entry + raw + [controls(v, layout)],
                    ix=layout[2],
                    step=step,
                )
                box = partial(
                    patch_response.enclosure,
                    paired=paired_response(g, layout, response.verified),
                    area_operator=operator,
                )
            cert = direction[side]
            if rec != cert["record"]:
                raise ValueError("different load path")
            prior = (
                incoming(total, cert)
                if step in (FIRST, END + 1)
                else attenuate(total, cert["rate_ppb"])
            )
            prior = apply_transport(transported, side, prior)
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
                seed=seed["sides"][side] if refine else None,
                corrections=0
                if reintegrate or deeper
                else len(updates)
                if updates
                else 1
                if resume_fine
                else 3
                if refine or step > 841
                else 0,
                update_depths=None if reintegrate or deeper else updates,
                reintegrate=reintegrate,
                deeper=deeper,
                refine_unresolved=step > 852,
                patch_loads=bool(updates),
                accelerate=step >= 848 and not (reintegrate or deeper),
                gram_loads=step >= 849,
                fine_projection=step >= 850,
                mixed_force=step >= 852,
                center_bound=project_center.projected if step >= 851 else None,
                integrator=method,
                final_update_depth=12
                if 844 <= step < 847 and not resume_fine
                else None,
                separate_loads=step >= 846,
                resume_fine=resume_fine,
            )
            accumulate(row, total, prior)
            if transported is not None:
                row["transport"] = transported[side]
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
    cli.add_argument(
        "--refine",
        action="store_true",
        help="continue a verified unresolved candidate without replacing it",
    )
    cli.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    args = cli.parse_args()
    if args.refine and args.step not in RESTARTS:
        cli.error("no verified starting record for this step")
    dest = RESTARTS[args.step][1] if args.refine else output(args.step)
    if dest.exists() and not args.check:
        cli.error("use --check for an existing report")
    write(
        run(
            args.parent, args.stop, args.step, refine=args.refine, workers=args.workers
        ),
        dest,
        args.check,
    )
