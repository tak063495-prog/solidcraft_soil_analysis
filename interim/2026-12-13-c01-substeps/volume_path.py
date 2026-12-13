"""Audit all saved MC void ratios against the original mesh and total displacements."""

import argparse
from pathlib import Path

import numpy as np
from assess import GRID, STAGES
from current_audit import replay
from uniform import (
    GROUND,
    HERE,
    LEVELS,
    MESH,
    Fields,
    level_dir,
    read,
    require,
    save,
    sha,
)
from volume_audit import reconstruct, seed


def from_nodes(displacements, operators, e0):
    """Reconstruct all six strains directly from the independently built B matrices."""
    require(
        displacements.ndim == 3
        and displacements.shape[-1] == 3
        and len(displacements) > 0
        and np.isfinite(displacements).all(),
        "invalid displacement history",
    )
    flat = displacements.reshape(len(displacements), -1)
    strains = []
    for q, indices in operators:
        b = q["b"]
        require(
            b.ndim == 3
            and b.shape[1:] == (6, len(indices))
            and np.isfinite(b).all()
            and np.all((indices >= 0) & (indices < flat.shape[1])),
            "invalid element operator",
        )
        strains.append(
            (flat[:, indices] @ b.reshape(-1, len(indices)).T).reshape(
                len(flat), len(b), 6
            )
        )
    strain = np.concatenate(strains, axis=1)
    return strain, reconstruct(strain, e0)


def differences(stored, rebuilt):
    require(
        stored.shape == rebuilt.shape
        and stored.ndim == 2
        and stored.size > 0
        and np.isfinite(stored).all()
        and np.isfinite(rebuilt).all()
        and np.all(stored > 0)
        and np.all(rebuilt > 0),
        "invalid void ratio",
    )
    delta = np.abs(stored - rebuilt)
    sample, point = np.unravel_index(delta.argmax(), delta.shape)
    # For finite positive binary64 values their unsigned bit patterns are ordered.
    a = np.asarray(stored, dtype=np.float64).view(np.uint64)
    b = np.asarray(rebuilt, dtype=np.float64).view(np.uint64)
    steps = np.maximum(a, b) - np.minimum(a, b)
    return {
        "components": int(delta.size),
        "changed": int(np.count_nonzero(steps)),
        "max_binary64_steps": int(steps.max()),
        "max_absolute": float(delta[sample, point]),
        "peak_sample": int(sample) + 1,
        "point_index": int(point),
    }


def audit_history(folder, entry):
    require(sha(folder / "input.json") == entry["input_sha256"], "changed input")
    history = replay(folder, entry)
    case = read(folder / "input.json")
    mesh, ground = read(MESH), read(GROUND)
    e0 = seed()
    source = Fields(folder / "fields", GRID, "native")
    op = source.study.prior.operators(mesh, ground, case, "cut")
    require(
        ground["initialization"]["geostatic"]["initial_boundary_factor"] == 0
        and not op.boundary.any()
        and len(op.ops) == 12
        and all(s["kind"] == "boundary" for s in case["stages"]),
        "expected fixed bodies and zero seed displacement",
    )
    report = {}
    for i, name in enumerate(STAGES):
        selected = slice(i * GRID, (i + 1) * GRID)
        u = history.grid("u", GRID)[selected]
        strain = history.grid("strain", GRID)[selected]
        stored = history.grid("void", GRID)[selected]
        require(
            not history.grid("plastic_strain", GRID)[selected].any()
            and not history.grid("equivalent_plastic_strain", GRID)[selected].any(),
            "unexpected bulk plasticity",
        )
        require(
            u.shape == (GRID, 54, 3)
            and strain.shape == (GRID, 324, 6)
            and stored.shape == (GRID, 324),
            "incomplete stage",
        )
        rebuilt_strain, rebuilt = from_nodes(u, op.ops, e0)
        report[name] = {
            "max_strain_component_difference": float(
                np.max(np.abs(strain - rebuilt_strain))
            ),
            "from_total_displacement": differences(stored, rebuilt),
            "from_reported_strain": differences(stored, reconstruct(strain, e0)),
        }
    return report


def matched_inputs(before, after):
    require(
        before.keys() == after.keys()
        and all(before[k] == after[k] for k in before if k != "fields"),
        "different control inputs or trial history",
    )
    names = before["fields"]["fields"].keys()
    require(
        len(names) == 22
        and "void" in names
        and {**before["fields"], "fields": None} == {**after["fields"], "fields": None}
        and names == after["fields"]["fields"].keys()
        and all(
            before["fields"]["fields"][k] == after["fields"]["fields"][k]
            for k in names
            if k != "void"
        ),
        "different non-volume field",
    )


def controlled(base, reference):
    before_file, after_file = HERE / "current.json", HERE / "reference-volume.json"
    prior = read(before_file)["routes"]["original"]["levels"]
    trial = read(after_file)["levels"]
    levels = {}
    for n in LEVELS:
        key = str(n)
        a, b = prior[key], trial[key]
        matched_inputs(a, b)
        levels[key] = {
            "trace_sha256": a["trace_sha256"],
            "incremental": audit_history(level_dir(base, "original", n, True), a),
            "seed": audit_history(level_dir(reference, "original", n, True), b),
        }
    return {
        "incremental_sha256": sha(before_file),
        "seed_sha256": sha(after_file),
        "levels": levels,
    }


def audit(folder, route):
    if route == "ninety":
        from fixed_transfer import NINETY, location, validated

        report = NINETY
        source = validated(folder)
        paths = {str(n): location(folder, n) for n in LEVELS}
    elif route == "midpoint":
        from mid_reclosure import MID, checked_mid
        from mid_reclosure import folder as mid_folder

        report = MID
        source = checked_mid(folder)
        paths = {str(n): mid_folder(folder, n) for n in LEVELS}
    elif route == "closing":
        from fixed_reclosure import CLOSING, checked_closing, fine_folder

        report = CLOSING
        source = checked_closing(folder)
        paths = {str(n): fine_folder(folder, n) for n in LEVELS}
    elif route == "loading":
        from loading_work import LOADING, checked_loading, shear_output

        report = LOADING
        source = checked_loading(folder)
        paths = {str(n): shear_output(folder, n) for n in LEVELS}
    elif route == "paired":
        from paired_floor import PAIRED, checked_pair, output

        report = PAIRED
        source = checked_pair(folder)
        paths = {str(n): output(folder, n) for n in LEVELS}
    elif route == "recontact":
        from recontact_floor import checked_trial, destination

        report = HERE / "recontact-floor.json"
        source = checked_trial(folder, report)
        paths = {str(n): destination(folder, n) for n in LEVELS}
    elif route == "reduced":
        from boundary_options import folder as reduced
        from boundary_options import verify

        report = HERE / "boundary-comparison.json"
        source = read(report)
        require(
            source["control"]["driver_sha256"] == verify(folder)["driver_sha256"],
            "different release",
        )
        paths = {str(n): reduced(folder, n, True) for n in LEVELS}
    else:
        require(route in ("original", "alternate"), "unexpected path")
        report = HERE / ("reload.json" if route == "original" else "reload-pair.json")
        source = read(report)
        if route == "alternate":
            source = source["report"]
        paths = {str(n): level_dir(folder, route, n, True) for n in LEVELS}
    return {
        "route": route,
        "source_sha256": sha(report),
        "mesh_sha256": sha(MESH),
        "ground_sha256": sha(GROUND),
        "levels": {
            key: audit_history(path, source["levels"][key])
            for key, path in paths.items()
        },
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument(
        "route",
        choices=(
            "original",
            "alternate",
            "reduced",
            "recontact",
            "paired",
            "loading",
            "closing",
            "midpoint",
            "ninety",
            "matched",
        ),
    )
    cli.add_argument("out", type=Path)
    cli.add_argument(
        "--reference", type=Path, help="seed-only driver output for matched checks"
    )
    args = cli.parse_args()
    if args.route == "matched":
        if not args.reference:
            cli.error("matched requires --reference")
        result = controlled(args.work.resolve(), args.reference.resolve())
    else:
        if args.reference:
            cli.error("--reference is for matched checks only")
        result = audit(args.work.resolve(), args.route)
    save(args.out, result)
