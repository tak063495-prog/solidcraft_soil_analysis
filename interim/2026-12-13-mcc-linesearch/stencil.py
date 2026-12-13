"""Recheck NC-01 primal derivatives without changing the outer strain radius or solver."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from batch import HERE, ORDER, STRESS, require, save, sha, validate
from doubling import decide
from doubling_tangents import data, plan
from study import peak
from tangents import perturbed, receive

RADIUS = 2e-7
BASE = HERE / "doubling-tangents.json"
BASE_SHA = "acfb549ab935ffef4231fa427d6c85fcc878495fc066a05654b587d8cadd2ba1"
MIXED = np.eye(6) - np.ones((6, 6)) / 3


def moved(items, h):
    """Six orthonormal directions in engineering component space."""
    for item in items:
        for j, row in enumerate(MIXED):
            for sign in (1, -1):
                strain = [
                    x + sign * h * float(v)
                    for x, v in zip(item["strain"], row, strict=True)
                ]
                yield dict(item, strain=strain, id=f"{item['id']}/mixed/{j}/{sign}")


def derivative(stress, h, basis):
    # Row j gives six stress responses to a perturbation along basis[j].
    # A strain-axis derivative table is tangent_column_major reshaped in C order.
    require(
        np.isfinite(h)
        and h > 0
        and stress.ndim == 4
        and stress.shape[1:] == (6, 2, 6)
        and basis.shape == (6, 6)
        and np.max(np.abs(basis.T @ basis - np.eye(6))) < 1e-14,
        "invalid difference grid",
    )
    response = (stress[:, :, 0] - stress[:, :, 1]) / (2 * h)
    result = basis.T @ response
    require(np.isfinite(result).all(), "invalid derivative")
    return result


def fourth(outer, inner):
    require(
        outer.shape == inner.shape and outer.ndim == 3 and outer.shape[1:] == (6, 6),
        "different grids",
    )
    return inner + (inner - outer) / 3


def errors(calls, estimate, analytic):
    require(
        estimate.shape == analytic.shape == (len(calls), 6, 6),
        "wrong tangent dimensions",
    )
    norm = np.linalg.norm(estimate, axis=(1, 2))
    diff = np.abs(estimate - analytic)
    require(
        np.isfinite(diff).all() and np.isfinite(norm).all() and (norm > 0).all(),
        "invalid scale or tangent",
    )
    relative = np.linalg.norm(diff, axis=(1, 2)) / norm
    element = np.max(diff / (1 + np.abs(estimate)), axis=(1, 2))
    require(np.isfinite(relative).all() and np.isfinite(element).all(), "invalid error")
    passed = (relative < 2e-8) & (element < 1e-6)

    def maximum(values):
        return peak(dict(enumerate(map(float, values))), calls)

    return {
        "both": int(passed.sum()),
        "evaluated": len(calls),
        "element_passes": int((element < 1e-6).sum()),
        "frobenius_passes": int((relative < 2e-8).sum()),
        "max_element": maximum(element),
        "max_relative_frobenius": maximum(relative),
        "unmet_ids": [calls[i][0]["id"] for i in np.flatnonzero(~passed)],
    }


def collect(folder, tag, items, centers, basis, h, exe):
    samples = list((perturbed if basis == "axis" else moved)(items, h))
    file = folder / (
        f"{tag}-{h}.jsonl" if basis == "axis" else f"{tag}-mixed-{h}.jsonl"
    )
    raw, checks = receive(file, samples, "--primal", exe)
    stress = []
    for i, (item, row) in enumerate(zip(samples, raw, strict=True)):
        require(
            validate(item, row, primal=True) is not None,
            "failed perturbation " + item["id"],
        )
        require(
            row["update"]["plastic_substeps"]
            == centers[i // 12]["update"]["plastic_substeps"],
            "plastic count changed " + item["id"],
        )
        stress.append(row["update"]["state"][STRESS])
    basis_matrix = np.eye(6) if basis == "axis" else MIXED
    return derivative(
        np.asarray(stress).reshape(len(items), 6, 2, 6), h, basis_matrix
    ), checks


def audit(batch, entries, prior, work, exe=None):
    require(sha(BASE) == BASE_SHA, "unrecognized control report")
    base = json.loads(BASE.read_bytes())
    probe = base["probe_sha256"]
    if exe is not None:
        require(sha(exe) == probe, "wrong derivative probe")
        work.mkdir()
    result = {
        "probe_sha256": probe,
        "baseline_sha256": BASE_SHA,
        "outer": RADIUS,
        "inner": RADIUS / 2,
        "mixed": MIXED.tolist(),
    }
    for tag, (calls, records) in data(batch, entries).items():
        pairs, methods = plan(calls, records)
        baseline = HERE / ("doubling.json" if tag == "P9" else "entry-doubling.json")
        digest = hashlib.sha256(
            (
                json.dumps(decide(calls, records), indent=2, allow_nan=False) + "\n"
            ).encode()
        ).hexdigest()
        require(
            digest == json.loads(baseline.read_bytes())["selection_sha256"],
            "different partition choices",
        )
        items = [dict(calls[i][0], count=calls[i][0]["count"] * f) for i, f in pairs]
        centers = [records[f][i] for i, f in pairs]
        table = np.array([c[ORDER] for c in centers]).reshape(len(pairs), 6, 6)
        positions = {pair: i for i, pair in enumerate(pairs)}
        hashes = {}
        summary = {}
        for basis in ["axis", "mixed"]:
            grids = []
            for h in [RADIUS, RADIUS / 2]:
                cached = basis == "axis" and h == RADIUS
                if exe is not None:
                    require(
                        not (work / "stop").exists() and sha(exe) == probe,
                        "stop or changed probe",
                    )
                values, checks = collect(
                    prior if cached else work,
                    tag,
                    items,
                    centers,
                    basis,
                    h,
                    None if cached else exe,
                )
                if cached:
                    require(
                        checks == base[tag]["hashes"][str(h)],
                        "unverified outer stresses",
                    )
                require(exe is None or sha(exe) == probe, "changed probe")
                hashes[f"{basis}-{h}"] = checks
                grids.append(values)
                print(tag, basis, h, len(items) * 12, flush=True)
            grids.append(fourth(*grids))
            summary[basis] = {}
            for method, sub in methods.items():
                ix = [positions[p] for p in sub]
                full, half, high = [errors(calls, g[ix], table[ix]) for g in grids]
                if basis == "axis":
                    original = base[tag]["methods"][method][0]
                    require(
                        all(
                            full[k] == original[k]
                            for k in [
                                "both",
                                "evaluated",
                                "element_passes",
                                "frobenius_passes",
                                "unmet_ids",
                            ]
                        ),
                        "different original decision",
                    )
                summary[basis][method] = {"outer": full, "half": half, "fourth": high}
        result[tag] = {
            "distinct_partitions": len(items),
            "new_primal_calls": 36 * len(items),
            "checks": hashes,
            "selection_sha256": digest,
            "results": summary,
        }
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for field in ("batch", "entries", "prior", "work", "output"):
        cli.add_argument(field, type=Path)
    cmd = cli.add_mutually_exclusive_group()
    cmd.add_argument("--run", type=Path)
    cmd.add_argument("--check", action="store_true")
    args = cli.parse_args()
    report = audit(args.batch, args.entries, args.prior, args.work, args.run)
    if args.check:
        require(
            report == json.loads(args.output.read_bytes()),
            "different derivative report",
        )
    else:
        save(args.output, report)
