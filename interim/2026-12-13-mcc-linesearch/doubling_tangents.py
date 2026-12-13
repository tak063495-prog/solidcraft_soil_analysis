"""Check fixed-partition tangent responses at the chosen and 16x subdivisions."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from batch import HERE, LEVELS, ORDER, STRESS, check, require, save, scaled, sha
from doubling import decide
from entry_doubling import source
from study import load
from tangents import WIDTHS, assess, perturbed, receive


def data(batch, entries):
    p9, original, meta = load(batch)
    require(
        meta == json.loads((HERE / "comparison.json").read_bytes())["manifest"],
        "wrong baseline",
    )
    p20, first = source()
    entry = json.loads((HERE / "entry-doubling.json").read_bytes())
    levels = {1: first}
    for f in LEVELS[1:]:
        file = entries / f"entry-{f}.jsonl"
        require(
            sha(file) == entry["levels"][str(f)]["outputs"], "different P20 responses"
        )
        levels[f] = check(scaled(p20, f), file.read_bytes())
    return {"P9": (p9, original), "P20": (p20, levels)}


def plan(calls, records):
    choices = decide(calls, records)
    fixed = [(i, 16) for i in range(len(calls))]
    selected = [(i, c["factor"]) for i, c in enumerate(choices)]
    require(all(f in LEVELS for _, f in selected), "incomplete selection")
    unique = list(dict.fromkeys(fixed + selected))
    return unique, {"fixed_16": fixed, "selected": selected}


def extrapolate(coarse, fine, tangent):
    """Remove the leading h² term for a tenfold reduction in difference width."""
    require(
        coarse.shape == fine.shape == tangent.shape and coarse.shape[1:] == (6, 6),
        "expected six strain directions and six stress responses",
    )
    combined = fine + (fine - coarse) / 99
    distance = np.abs(combined - tangent)
    scale = np.linalg.norm(combined, axis=(1, 2))
    require(
        np.isfinite(distance).all() and np.isfinite(scale).all() and (scale > 0).all(),
        "invalid extrapolation",
    )
    component = np.max(distance / (1 + np.abs(combined)), axis=(1, 2))
    norm = np.linalg.norm(distance, axis=(1, 2)) / scale
    return component, norm


def correction(earlier, current, analytic, h, calls):
    component, norm = extrapolate(earlier, current, analytic)
    missed = np.flatnonzero((component >= 1e-6) | (norm >= 2e-8))
    return {
        "fine_width": h,
        "both": len(calls) - len(missed),
        "max_element": float(np.max(component)),
        "max_relative_frobenius": float(np.max(norm)),
        "unmet_ids": [calls[i][0]["id"] for i in missed],
    }


def audit(batch, entries, work, exe=None):
    probe = json.loads((HERE / "tangent-check.json").read_bytes())["binary"]["sha256"]
    if exe is not None:
        require(sha(exe) == probe, "different derivative probe")
        work.mkdir()
    result = {"probe_sha256": probe}
    for key, (calls, records) in data(batch, entries).items():
        factors, methods = plan(calls, records)
        baseline = "doubling.json" if key == "P9" else "entry-doubling.json"
        selection = (
            json.dumps(decide(calls, records), indent=2, allow_nan=False) + "\n"
        ).encode()
        require(
            hashlib.sha256(selection).hexdigest()
            == json.loads((HERE / baseline).read_bytes())["selection_sha256"],
            "unrecognized partition choices",
        )
        groups = {k: [] for k in methods}
        paired = {k: [] for k in methods}
        previous = {}
        positions = {pair: i for i, pair in enumerate(factors)}
        items = [dict(calls[i][0], count=calls[i][0]["count"] * f) for i, f in factors]
        checks = {}
        for h in WIDTHS:
            if exe is not None:
                require(
                    not (work / "stop").exists() and sha(exe) == probe,
                    "stop or changed derivative probe",
                )
            samples = list(perturbed(items, h))
            raw, checks[str(h)] = receive(
                work / f"{key}-{h}.jsonl", samples, "--primal", exe
            )
            require(exe is None or sha(exe) == probe, "changed derivative probe")
            for method, pairs in methods.items():
                order = [positions[p] * 12 + j for p in pairs for j in range(12)]
                level = [records[f][i] for i, f in pairs]
                score = assess(
                    calls,
                    range(len(calls)),
                    level,
                    [samples[j] for j in order],
                    [raw[j] for j in order],
                    h,
                )
                groups[method].append(score)
                require(
                    not score["failed"] and not score["plastic_count_changes"],
                    "cannot extrapolate across a failed or changed branch",
                )
                stresses = np.array(
                    [raw[j]["update"]["state"][STRESS] for j in order]
                ).reshape(-1, 6, 2, 6)
                matrix = (stresses[:, :, 0] - stresses[:, :, 1]) / (2 * h)
                if method in previous:
                    require(
                        abs(groups[method][-2]["width"] / h - 10) < 1e-12,
                        "different width ratio",
                    )
                    analytic = np.array([r[ORDER] for r in level]).reshape(-1, 6, 6)
                    paired[method].append(
                        correction(previous[method], matrix, analytic, h, calls)
                    )
                previous[method] = matrix
                print(key, h, method, score["both"], flush=True)
        result[key] = {
            "distinct_partitions": len(items),
            "hashes": checks,
            "methods": groups,
            "richardson_diagnostic": paired,
        }
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("batch", "entries", "work", "report"):
        cli.add_argument(name, type=Path)
    control = cli.add_mutually_exclusive_group()
    control.add_argument("--run", type=Path)
    control.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = audit(args.batch, args.entries, args.work, args.run)
    if args.check:
        require(
            result == json.loads(args.report.read_bytes()), "changed tangent summary"
        )
    else:
        save(args.report, result)
