"""Fixed, continuously active C-01 bodies only. Use the seed volume at each trial."""

import argparse
from pathlib import Path

from uniform import GROUND, LEVELS, path_case, read, require, save
from volume_audit import measure, seed
from volume_update import build, solve, verify

SOURCE = "src/stages.rs"
ANCHOR = b"                        states[point] = update.state;"
ADDITION = b"""
                        // C-01 experiment only: same active bodies, with no state
                        // replacement and a zero-displacement geostatic seed.
                        let configuration = self.ground.initialization.geostatic.as_ref()
                            .ok_or_else(|| Error::Input("missing seed volume".into()))?;
                        let crate::geostatic::Seed::BodyStates { states: seeds } = &configuration.seed else {
                            return Err(Error::Input("expected body states".into()));
                        };
                        let body = &self.mesh.regions.iter()
                            .find(|r| r.id == self.mesh.region_ids[ei])
                            .ok_or_else(|| Error::Input("unknown region".into()))?.body;
                        let (Some(soil::State::MohrCoulomb(initial)), soil::State::MohrCoulomb(current)) =
                            (seeds.get(body), &mut states[point]) else {
                            return Err(Error::Input("expected fixed MC bodies".into()));
                        };
                        let mut volume_strain = 0.0;
                        for axis in 0..3 {
                            let mut component = 0.0;
                            for (i, &g) in e.dofs.iter().enumerate() {
                                component += q.b[(axis, i)] * u[g / 3][g % 3];
                            }
                            volume_strain += component;
                        }
                        current.void_ratio = initial.void_ratio
                            + (1. + initial.void_ratio) * volume_strain.exp_m1();
                        if !current.void_ratio.is_finite() || current.void_ratio <= 0. {
                            return Err(Error::Material("invalid seed volume trial".into()));
                        }"""


def reference(data):
    require(
        data.count(ANCHOR) == 1 and b"invalid seed volume trial" not in data,
        "unknown material loop",
    )
    suffix = ADDITION.replace(b"\n", b"\r\n") if b"\r\n" in data else ADDITION
    return data.replace(ANCHOR, ANCHOR + suffix)


def validate(base, work):
    return verify(base, work, source_file=SOURCE, update=reference)


def inputs():
    seed()
    geo = read(GROUND)["initialization"]["geostatic"]
    require(
        geo["initial_boundary_factor"] == 0 and geo["seed"]["kind"] == "body_states",
        "nonzero initial displacement",
    )
    for n in LEVELS:
        stages = path_case("original", n, refine_local=True)["stages"]
        require(
            len(stages) == 6 and all(s["kind"] == "boundary" for s in stages),
            "changed body history",
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("work", type=Path)
    action = p.add_mutually_exclusive_group()
    action.add_argument("--level", type=int, choices=LEVELS)
    action.add_argument("--audit", type=Path)
    args = p.parse_args()
    inputs()
    base, work = args.base.resolve(), args.work.resolve()
    if args.audit:
        result = measure(base, work, validate=validate)
        result["stage_sha256"] = validate(base, work)["compiled"][SOURCE]
        save(args.audit, result)
    elif args.level:
        solve(base, work, args.level, validate=validate)
    else:
        build(base, work, source_file=SOURCE, update=reference)
