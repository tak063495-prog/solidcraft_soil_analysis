"""Compare native opening refinements with the matching weighted reference."""

import argparse
from pathlib import Path

from matched_floor import LEVELS, add_modes, inputs, read, require, save, sha, stamp
from opening_gate import GRID, STAGES, evaluate, history
from opening_pair import fields, native, prefix
from work_split import HERE, NATIVE

SPLIT = STAGES.index("open")
PARTIAL_SHA = "c706d3ee5c49fa75b6d6a6f822975fc3e82c93b1e618f9be1a4efefce9bb9f0d"


def changes(base, new, *, label="matched"):
    table = {}
    for name in ("reaction", "plastic_dissipation"):
        a, b = base["fields"][name], new["fields"][name]
        table[name] = {}
        for key in ("common", "open", "recontact"):

            def row(report, key=key):
                source = (
                    report["common"] if key == "common" else report["by_stage"][key]
                )
                return {
                    k: source[k]
                    for k in ("coarse_norm", "fine_norm", "cosine", "meets")
                }

            table[name][key] = {"original": row(a), label: row(b)}
    return table


def audit(
    original,
    root,
    sizes=LEVELS,
    *,
    histories=None,
    opening_slip=False,
    partial_double=False,
    partial_only=None,
    partial_graded=False,
    recontact_75=False,
    recontact_75_mid=False,
):
    mode = {
        "opening_slip": opening_slip,
        "partial_double": partial_double,
        "partial_only": partial_only,
        "partial_graded": partial_graded,
        "recontact_75": recontact_75,
        "recontact_75_mid": recontact_75_mid,
    }
    partial = partial_double or partial_only is not None or partial_graded
    split = (
        STAGES.index("recontact")
        if partial_only == "recontact" or recontact_75 or recontact_75_mid
        else SPLIT
    )
    if partial:
        path, digest = HERE / "partial-12.json", PARTIAL_SHA
        if partial_graded:
            label = "partial_graded"
        else:
            label = "partial_double" if partial_double else "partial_" + partial_only
    else:
        path = HERE / "opening-75.json"
        digest = NATIVE[path.name]
        label = "opening_slip" if opening_slip else "matched"
        if recontact_75 or recontact_75_mid:
            label = "recontact_75_mid" if recontact_75_mid else "recontact_75"
    require(sha(path) == digest, "unexpected original study")
    reference = read(path)
    prior, rows, compared = {}, {}, {}
    base, new = [], []
    for n in sizes:
        k = str(n)
        parent, folder = original / k, root / k
        a, x = native(parent, n, False, partial=partial)
        prior[k] = reference["levels"][k]
        require(
            a == {t: v for t, v in prior[k].items() if t != "matching_prefix"},
            "changed baseline",
        )
        rec = stamp(folder, n, **mode)
        require(
            read(folder / "receipt.json") == rec
            and read(folder / "options.json")
            == {
                "full_field_grid": GRID,
                "dissipation_history": str(folder / "dissipation.jsonl"),
            },
            "changed run",
        )
        config, _ = inputs(n, **mode)
        b, y = history(folder, config, rec["dissipation.jsonl"])
        b.update(receipt=rec, fields=y.meta)
        compared[k] = {
            **prefix(a, b, (parent, folder), split=split),
            **fields(x, y, split=split),
            "extra_attempts": b["attempts"] - a["attempts"],
            "extra_accepted": b["accepted"] - a["accepted"],
        }
        rows[k] = b
        base.append(x)
        new.append(y)
        if histories is not None:
            histories[n] = x, y
        print(k, b["complete"], b["within_cap"], compared[k], flush=True)
    current = evaluate(rows, new, partial=partial)
    out = {"reference": sha(path), "comparison": compared, label: current}
    if tuple(sizes) == tuple(LEVELS):
        require(
            evaluate(prior, base, partial=partial) == reference,
            "different reference scores",
        )
        if "fields" in current:
            out["changes"] = changes(reference, current, label=label)
        print("passed", current["passed"], flush=True)
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for field in ("original", "root", "output"):
        cli.add_argument(field, type=Path)
    cli.add_argument("--level", type=int, choices=LEVELS)
    add_modes(cli)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    result = audit(
        a.original,
        a.root,
        (a.level,) if a.level else LEVELS,
        opening_slip=a.opening_slip,
        partial_double=a.partial_double,
        partial_only=a.partial_only,
        partial_graded=a.partial_graded,
        recontact_75=a.recontact_75,
        recontact_75_mid=a.recontact_75_mid,
    )
    if a.check:
        require(result == read(a.output), "different opening comparison")
    else:
        save(a.output, result)
