"""Keep the full cumulative gate and verify the prefix before isolated reload."""

import json

import numpy as np
from assess import GRID, STAGES, metric
from current_audit import compare
from dissipation_origin import NAME, decompose, grid
from precision_transfer import exceptions
from reference_volume import SOURCE, validate
from reload import verify_reload
from uniform import HERE, LEVELS, level_dir, read, require, sha
from volume_audit import measure

BEFORE = STAGES.index("reload")


def sensitivity(values):
    """Hold subsequent dissipation increments fixed. This is not an acceptance test."""
    reload_jump = values[:, -GRID - 1 : -GRID] - values[:, -2 * GRID - 1 : -2 * GRID]
    residual = reload_jump - reload_jump[-1]
    total = values[:, -GRID:]
    return [
        {
            "remaining_fraction": p,
            **{
                k: v
                for k, v in metric(NAME, *(total - (1 - p) * residual)).items()
                if k != "meets"
            },
        }
        for p in (1.0, 0.75, 0.5, 0.25, 0.0)
    ]


def prefix(path, level):
    require(sha(path) == level["trace_sha256"], "trace changed")
    rows = path.read_bytes().splitlines()
    count = sum(s["attempts"] for s in level["stages"][:BEFORE])
    require(
        len(rows) == level["attempts"]
        and 0 < count < len(rows)
        and json.loads(rows[count])["stage"] == "reload"
        and all(json.loads(row)["stage"] in STAGES[:BEFORE] for row in rows[:count]),
        "invalid stage prefix",
    )
    return rows[:count]


def validate_prefix(first, last, deltas):
    require(first == last, "pre-reload attempt difference")
    if deltas["complete"]:
        require(
            len(deltas["fields"]) == 22
            and all(
                row["first_changed_grid_index"] is None
                or row["first_changed_grid_index"] >= BEFORE * GRID
                for row in deltas["fields"].values()
            ),
            "pre-reload field difference",
        )


def audit(base, work, reference):
    old = read(HERE / "reference-volume.json")
    prior = validate(base, reference)
    require(
        prior["driver_sha256"] == old["driver_sha256"]
        and prior["compiled"][SOURCE] == old["stage_sha256"],
        "prior changed",
    )
    result = measure(base, work, validate=verify_reload)
    check = verify_reload(base, work)
    require(
        check["compiled"][SOURCE] != old["stage_sha256"]
        and check["compiled"]["src/mc.rs"] == old["material_sha256"],
        "unexpected code",
    )
    changes = {}
    original = []
    current = []
    for n in LEVELS:
        key = str(n)
        left = level_dir(reference, "original", n, True)
        right = level_dir(work, "original", n, True)
        before = old["levels"][key]
        after = result["levels"][key]
        changes[key] = compare(left, right, before, after)
        fixed = prefix(left / "trace.jsonl", before)
        validate_prefix(fixed, prefix(right / "trace.jsonl", after), changes[key])
        changes[key]["unchanged_prefix_attempts"] = len(fixed)
        original.append(grid(left / "dissipation.jsonl", before))
        if after["complete"]:
            current.append(grid(right / "dissipation.jsonl", after))
    baseline = np.stack(original)
    previous = read(HERE / "dissipation-origin.json")
    require(
        decompose(baseline)["cumulative"] == previous["cumulative"], "changed baseline"
    )
    result["sensitivity"] = sensitivity(baseline)
    result["stage_sha256"] = check["compiled"][SOURCE]
    result["seed_volume_sha256"] = sha(HERE / "reference-volume.json")
    result["seed_comparisons"] = changes
    result["seed_exceptions"] = exceptions(old)
    result["return_decomposition"] = None
    if len(current) == len(LEVELS):
        details = decompose(np.stack(current))
        require(
            {"points": GRID, **details["cumulative"]}
            == result["fields"][NAME]["by_stage"]["return"],
            "changed cumulative gate",
        )
        result["return_decomposition"] = details
    return result
