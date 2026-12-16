"""Check archived Griffiths witnesses or rebuild them into a new directory."""

import argparse
import gzip
import json
import tempfile
from pathlib import Path

import numpy as np
from airy import operator, stress
from limit_proof import GEOM_SHA, inspect, require, save
from slope_limit import HERE, velocity

STRESS = [(1, 1349), (2, 1369), (4, 1374)]
VELOCITY = [
    (1, 1750),
    (2, 1572),
    (4, 1490),
    (8, 1443),
    (16, 1416),
    (24, 1406),
    (32, 1402),
]
BRIDGE = (1, 2, 4)


def generate(folder):
    folder.mkdir(parents=True)
    for kind, levels in (("stress", STRESS), ("velocity", VELOCITY)):
        for n, k in levels:
            field = (
                stress(operator(n), k / 1000)[0]
                if kind == "stress"
                else velocity(n, k / 1000)[0]
            )
            np.save(folder / f"{kind}-{n}-{k}", field)
            print(save(folder, folder / "proofs", kind, n, k), flush=True)


def bridge(folder, exe, source):
    import work_bridge

    for n, k in VELOCITY:
        if n not in BRIDGE:
            continue
        proof = json.loads(
            gzip.decompress((source / f"proofs/velocity-{n}-{k}.json.gz").read_bytes())
        )
        cert = work_bridge.run(exe, folder / f"work-{n}", proof)
        (folder / f"work-{n}.json").write_text(
            json.dumps(cert, indent=2) + "\n", encoding="utf8"
        )


def verify(folder, discrete):
    result = {
        "geometry_sha256": GEOM_SHA,
        "static": [],
        "kinematic": [],
        "discrete": discrete,
    }
    for kind, name, levels in (
        ("stress", "static", STRESS),
        ("velocity", "kinematic", VELOCITY),
    ):
        for n, k in levels:
            data = inspect(folder / f"proofs/{kind}-{n}-{k}.json.gz")
            require(
                (data["kind"], data["n"], data["F"]) == (name, n, k / 1000),
                "incorrect identity",
            )
            result[name].append(data)
            print(name, n, k / 1000, flush=True)
    require(set(discrete) == set(map(str, BRIDGE)), "unexpected bridge levels")
    for witness in result["kinematic"]:
        n = witness["n"]
        if n not in BRIDGE:
            continue
        cert = discrete[str(n)]
        require(
            cert["integration_points"]
            == 27 * cert["active_elements"]
            == 27 * 2400 * n * n,
            "element count",
        )
        require(
            cert["all_constrained_components_exactly_zero"]
            and cert["excludes_admissible_discrete_equilibrium"]
            and not cert["continuum_collapse_or_stability_certified"],
            "discrete verdict",
        )
        gap = (
            cert["external_virtual_work_kn_m"]
            - cert["maximum_admissible_internal_virtual_work_kn_m"]
        )
        require(
            gap > cert["numerical_work_clearance_kn_m"] > 0
            and abs(gap - cert["virtual_work_excess_kn_m"]) < 1e-14,
            "work gap",
        )
        require(
            cert["minimum_relative_dual_margin"]
            >= cert["required_relative_dual_margin"]
            > 0,
            "dual margin",
        )
        require(
            abs((1 - witness["ratio_upper"]) * cert["external_virtual_work_kn_m"] - gap)
            < 2e-10,
            "different field",
        )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--generate", type=Path, help="new directory for an independent search"
    )
    parser.add_argument("--exe", type=Path, help="Rust CLI for the discrete checks")
    opts = parser.parse_args()
    if opts.generate:
        if not opts.exe:
            parser.error("--generate needs --exe")
        generate(opts.generate)
        bridge(opts.generate, opts.exe, opts.generate)
        checks = {
            str(n): json.loads((opts.generate / f"work-{n}.json").read_bytes())
            for n in BRIDGE
        }
        result = verify(opts.generate, checks)
        (opts.generate / "griffiths.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf8"
        )
    else:
        report = json.loads((HERE / "griffiths.json").read_bytes())
        require(verify(HERE, report["discrete"]) == report, "archive mismatch")
        print("All exact witnesses and discrete summaries agree.")
        if opts.exe:
            with tempfile.TemporaryDirectory(prefix="SC work ") as tmp:
                bridge(Path(tmp), opts.exe, HERE)
                for n in BRIDGE:
                    new = json.loads((Path(tmp) / f"work-{n}.json").read_bytes())
                    require(
                        new == report["discrete"][str(n)],
                        f"Rust certificate changed at {n}",
                    )
            print("All three Rust point audits reproduced.")
