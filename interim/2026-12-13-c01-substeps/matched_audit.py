"""Check matched contact substeps against the saved 75% reference."""

import argparse
from pathlib import Path

from matched_floor import LEVELS, inputs, read, require, save, sha, stamp
from opening_gate import GRID, STAGES, evaluate, history
from opening_pair import fields, native, prefix
from work_split import HERE, NATIVE

SPLIT = STAGES.index("open")


def changes(base, new):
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

            table[name][key] = {"original": row(a), "matched": row(b)}
    return table


def audit(original, root, sizes=LEVELS, *, histories=None):
    path = HERE / "opening-75.json"
    require(sha(path) == NATIVE[path.name], "unexpected original study")
    reference = read(path)
    prior, rows, compared = {}, {}, {}
    base, new = [], []
    for n in sizes:
        k = str(n)
        parent, folder = original / k, root / k
        a, x = native(parent, n, False)
        prior[k] = reference["levels"][k]
        require(
            a == {t: v for t, v in prior[k].items() if t != "matching_prefix"},
            "changed baseline",
        )
        rec = stamp(folder, n)
        require(
            read(folder / "receipt.json") == rec
            and read(folder / "options.json")
            == {
                "full_field_grid": GRID,
                "dissipation_history": str(folder / "dissipation.jsonl"),
            },
            "changed run",
        )
        config, _ = inputs(n)
        b, y = history(folder, config, rec["dissipation.jsonl"])
        b.update(receipt=rec, fields=y.meta)
        compared[k] = {
            **prefix(a, b, (parent, folder), split=SPLIT),
            **fields(x, y, split=SPLIT),
            "extra_attempts": b["attempts"] - a["attempts"],
            "extra_accepted": b["accepted"] - a["accepted"],
        }
        rows[k] = b
        base.append(x)
        new.append(y)
        if histories is not None:
            histories[n] = x, y
        print(k, b["complete"], b["within_cap"], compared[k], flush=True)
    current = evaluate(rows, new)
    out = {"reference": sha(path), "comparison": compared, "matched": current}
    if tuple(sizes) == tuple(LEVELS):
        require(evaluate(prior, base) == reference, "different reference scores")
        if "fields" in current:
            out["changes"] = changes(reference, current)
        print("passed", current["passed"], flush=True)
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for field in ("original", "root", "output"):
        cli.add_argument(field, type=Path)
    cli.add_argument("--level", type=int, choices=LEVELS)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    result = audit(a.original, a.root, (a.level,) if a.level else LEVELS)
    if a.check:
        require(result == read(a.output), "different matched comparison")
    else:
        save(a.output, result)
