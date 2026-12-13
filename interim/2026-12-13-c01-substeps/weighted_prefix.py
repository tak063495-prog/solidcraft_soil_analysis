"""Check identical fields and trial records through recontact before changing reversal."""

import argparse
from pathlib import Path

from boundary_audit import contrast
from closed_step import study_files
from fixed_transfer import same_prefix
from route_report import GRID, HASHES, HERE, LEVELS, STAGES, read, replay, require, sha
from uniform import save

CONTROL = HERE / "weighted-step.json"


def common(change, names):
    require(tuple(change["trials"]) == STAGES, "different trial ledger")
    require(len(names) == 22 and len(set(names)) == 22, "different field count")
    require(
        change["changed_fields_by_stage"] is not None, "incomplete field comparison"
    )
    same_prefix(change, "reverse")
    require(
        "reverse" in change["changed_fields_by_stage"].get("u", []),
        "missing reversal change",
    )
    return {
        "matched_trials": {
            stage: item["before"]
            for stage, item in change["trials"].items()
            if STAGES.index(stage) < STAGES.index("reverse")
        },
        "matched_samples": GRID * STAGES.index("reverse"),
        "fields": sorted(names),
        "changed_after_recontact": change["changed_fields_by_stage"],
    }


def verify(parent, work, other_path):
    control, other = read(CONTROL), read(other_path)
    require(
        control["build"] == other["build"] == read(work / "build.json")
        and other["build"]["proposal"] == "slip-weight-4"
        and other["route"] == "alternate"
        and other["baseline_sha256"] == HASHES["alternate"]
        and control["baseline_sha256"] == HASHES["original"],
        "different study",
    )
    levels = {}
    for n in LEVELS:
        if str(n) not in other["levels"]:
            continue
        pairs = []
        for route, report in (("original", control), ("alternate", other)):
            entry = report["levels"][str(n)]
            _, path, _, _, ref = study_files(parent, work, n, route, weighted=True)
            require(
                entry["input_sha256"]
                == ref["input_sha256"]
                == sha(path / "input.json"),
                "different route input",
            )
            pairs.append((path, entry))
        (a, old), (b, new) = pairs
        h = replay(b, new)
        diff = contrast(a, old, b, new, h)
        names = set(old["fields"]["fields"])
        require(names == set(h.meta["fields"]), "different field sets")
        levels[str(n)] = common(diff, names)
    require(levels and levels.keys() == other["levels"].keys(), "unexpected levels")
    return {
        "original_sha256": sha(CONTROL),
        "alternate_sha256": sha(other_path),
        "levels": levels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("parent", "work", "alternate", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = verify(args.parent, args.work, args.alternate)
    if args.check:
        require(result == read(args.output), "changed paired comparison")
    else:
        save(args.output, result)
    for n, row in result["levels"].items():
        print(n, row["matched_trials"], row["matched_samples"], len(row["fields"]))
