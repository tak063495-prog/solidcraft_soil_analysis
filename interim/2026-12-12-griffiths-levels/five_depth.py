"""Replay five Griffiths depth planes from separate verified jobs at equal loads."""

import argparse
import base64
import hashlib
import json
from itertools import combinations
from pathlib import Path

import numpy as np
from audit_level import (
    HERE,
    MIRROR,
    PRISMS,
    REFERENCE,
    STRAIGHT,
    comparison,
    sha,
    two_layer_files,
)
from audit_managed import original, require
from retain import verify
from secant_path import accepted, checked_history, read, read_snapshot, verified_job

DEPTHS = (0.0, 0.25, 0.5, 0.75, 1.0)
LAYERS = (STRAIGHT, MIRROR)
SHAPE = (5, 861, 2)
TEMPLATE = HERE / "five-depth.template.html"
PAGE = HERE / "five-depth.html"
START = '<script id="data" type="application/json">'
END = "</script>"


def geometry():
    reference = comparison.load_reference(REFERENCE)
    meshes = [json.loads(two_layer_files(tag)["mesh.json"]) for tag in LAYERS]
    mesh = meshes[0]
    require(
        all(mesh[k] == meshes[1][k] for k in ("nodes", "node_sets")),
        "different grid or supports",
    )
    xyz = np.asarray(mesh["nodes"])
    planes = []
    for d in DEPTHS:
        ids = np.flatnonzero(xyz[:, 1] == d)
        planes.append(ids[np.lexsort((xyz[ids, 2], xyz[ids, 0]))])
    grid = np.stack(planes)
    pos = xyz[grid][:, :, [0, 2]]
    require(
        grid.shape == SHAPE[:2]
        and np.array_equal(np.sort(grid.ravel()), np.arange(len(xyz)))
        and np.all(pos == pos[0]),
        "unpaired planes",
    )
    mapping = comparison.sample_nodes(mesh, reference)
    index = {v: i for i, v in enumerate(grid[0])}
    subset = np.array([index[v] for v in mapping[comparison.DEPTHS[0]]])
    require(
        np.array_equal(grid[::2, subset], [mapping[d] for d in comparison.DEPTHS]),
        "wrong reference nodes",
    )
    fixed = np.zeros((len(xyz), 2), bool)
    for axis, key in enumerate(("fixed_x", "fixed_z")):
        fixed[mesh["node_sets"][key], axis] = True
    targets = np.asarray(reference["displacement_xz_m"])
    sites = pos[0].tolist()
    numbers = [None] * len(sites)
    for i, k in enumerate(subset):
        numbers[k] = i + 1
    return (
        grid,
        fixed,
        subset,
        {
            "xz": sites,
            "ids": grid.tolist(),
            "reference": numbers,
            "depths": list(DEPTHS),
            "scale_m": float(np.linalg.norm(targets, axis=1).max()),
        },
    )


def peak(values, planes, sites):
    pairs = list(combinations(planes, 2))
    norms = np.array(
        [np.linalg.norm(values[a, sites] - values[b, sites], axis=1) for a, b in pairs]
    )
    i, j = np.unravel_index(norms.argmax(), norms.shape)
    return {
        "site": int(sites[j]),
        "planes": list(pairs[i]),
        "gap_mm": float(norms[i, j] * 1000),
    }


def evaluate(values, subset):
    require(
        values.shape == SHAPE and np.isfinite(values).all(),
        "invalid displacement field",
    )
    return {
        "three": peak(values, (0, 2, 4), subset),
        "five": peak(values, range(5), subset),
        "all": peak(values, range(5), np.arange(861)),
        "reflection_mm": float(
            np.linalg.norm(values - values[::-1], axis=2).max() * 1000
        ),
    }


def record(run, gen, digest, previous, geometry_data, final_samples=None):
    grid, fixed, subset, _ = geometry_data
    final = final_samples is not None
    geo = run["geostatic"]
    t = geo["progress"]
    require(final == (gen is None), "wrong state")
    trace = accepted(geo["attempts"], t)
    checked_history(
        run, len(trace["rows"]) if final else gen * 8, previous, final=final
    )
    state = geo["last_committed"]
    raw = np.asarray(state["displacement_m"])
    require(
        raw.shape == (4305, 3)
        and np.all(raw[:, 1] == 0)
        and np.all(raw[:, [0, 2]][fixed] == 0)
        and state["active_elements"] == [True] * 2400,
        "different boundary conditions",
    )
    values = raw[grid][:, :, [0, 2]]
    stats = evaluate(values, subset)
    if final:
        require(
            np.array_equal(
                values[::2, subset], [final_samples[d] for d in comparison.DEPTHS]
            ),
            "different retained displacement",
        )
    field = values.astype("<f8").tobytes()
    return {
        "generation": gen,
        "progress": t,
        "source_sha256": digest,
        "accepted": [row["progress"] for row in trace["rows"]],
        "rejections": trace["rejections"],
        "newton": trace["corrections"],
        "gmres": trace["iterations"],
        "force": trace["rows"][-1]["force"],
        "field_sha256": hashlib.sha256(field).hexdigest(),
        "meters": base64.b64encode(field).decode("ascii"),
        **stats,
    }


def history(tag, job, snapshots, through, complete, layout, inspect_state=None):
    job = job.resolve(strict=True)
    binding, status = original(job)
    pin = read(HERE / "secant-input.json")
    files = binding["files_sha256"]
    require(
        files["inputs/mesh.json"] == PRISMS[tag]
        and all(
            files["inputs/" + n] == pin["files_sha256"][n]
            for n in ("ground.json", "case.json")
        )
        and files["solver/soil-fem-3d.exe"] == pin["identity"]["solver_binary_sha256"],
        "different case, solver, or mesh",
    )
    raw = (job / "job.json").read_bytes()
    manifest = verified_job(raw, PRISMS[tag])
    require(manifest["job_id"] == status["job_id"], "different job identity")
    frames = []
    previous = []
    for n in range(1, through + 1):
        folder = snapshots / f"generation-{n}"
        require((folder / "job.json").read_bytes() == raw, "different checkpoint job")
        rec, run = read_snapshot(folder, manifest)
        require(rec["generation"] == n, "unexpected generation")
        frames.append(record(run, n, rec["checkpoint_sha256"], previous, layout))
        if inspect_state is not None:
            frames[-1]["material"] = inspect_state(run)
        previous = run["geostatic"]["attempts"]
        del run
    verdict = None
    if complete:
        source = HERE / tag
        samples = verify(source)
        audit = read(source / "source.json")
        level = read(source / "level.json")
        require(
            status["state"] == "succeeded"
            and audit["job_id"] == manifest["job_id"]
            and audit["binding_sha256"] == sha(job / "job.json")
            and audit["level_sha256"] == sha(source / "level.json")
            and level["folder"] == tag
            and audit["result_sha256"]
            == sha(job / "result.json")
            == level["files_sha256"]["result.json"]
            and audit["identity"] == binding["identity"],
            "missing matching completed audit",
        )
        run = read(job / "result.json")
        require(run["provenance"] == binding["identity"], "different final source")
        end = record(run, None, audit["result_sha256"], previous, layout, samples)
        require(
            np.isclose(
                end["three"]["gap_mm"] * 0.001 / layout[-1]["scale_m"],
                level["depth_displacement_variation_over_max"],
                atol=1e-14,
                rtol=1e-12,
            ),
            "changed three-plane variation",
        )
        frames.append(end)
        if inspect_state is not None:
            end["material"] = inspect_state(run)
        verdict = {
            key: level[key]
            for key in (
                "displacement_sample_relative_L2_per_depth",
                "five_percent_verdict",
                "maximum_displacement_error_over_reference_max",
                "depth_displacement_variation_over_max",
                "maximum_displacement_error_passed",
                "depth_variation_passed",
            )
        }
    return {
        "tag": tag,
        "job_id": manifest["job_id"],
        "frames": frames,
        "verdict": verdict,
    }


def unpack(frame):
    field = base64.b64decode(frame["meters"], validate=True)
    require(
        hashlib.sha256(field).hexdigest() == frame["field_sha256"],
        "modified displacements",
    )
    return np.frombuffer(field, dtype="<f8").reshape(SHAPE)


def match(cases, expected=LAYERS):
    require([c["tag"] for c in cases] == list(expected), "unexpected pair of meshes")
    times = []
    for case in cases:
        levels = [frame["progress"] for frame in case["frames"]]
        require(
            levels and all(a < b <= 1 for a, b in zip([0, *levels], levels)),
            "non-increasing load",
        )
        times.append(levels)
    rows = []
    for t in sorted(set(times[0]) & set(times[1])):
        indices = [v.index(t) for v in times]
        a, b = [c["frames"][i] for c, i in zip(cases, indices, strict=True)]
        dist = np.linalg.norm(unpack(b) - unpack(a), axis=2)
        plane, site = np.unravel_index(dist.argmax(), dist.shape)
        rows.append(
            {
                "progress": t,
                "indices": indices,
                "same_history": a["accepted"] == b["accepted"]
                and a["rejections"] == b["rejections"],
                "max_change_mm": float(dist[plane, site] * 1000),
                "site": int(site),
                "plane": int(plane),
            }
        )
    require(rows, "no common accepted loads")
    return rows


def collect(straight, mirror, through, complete):
    layout = geometry()
    cases = [
        history(
            tag, job, job.with_name(job.name + "-snapshots"), through, complete, layout
        )
        for tag, job in zip(LAYERS, (straight, mirror), strict=True)
    ]
    return {
        **layout[-1],
        "complete": complete,
        "cases": cases,
        "pairs": match(cases),
        "improvement": improvement(cases),
    }


def improvement(cases):
    """Keep the original displacement limits independent of the extra five planes."""
    if not all(c["verdict"] is not None for c in cases):
        return None

    def measures(c):
        f = c["frames"][-1]
        v = c["verdict"]
        require(
            f["progress"] == 1 and f["generation"] is None, "unfinished measurement"
        )
        return (
            max(v["displacement_sample_relative_L2_per_depth"].values()),
            f["three"]["gap_mm"],
            f["five"]["gap_mm"],
        )

    a, b = cases
    reduced = all(y < x for x, y in zip(measures(a), measures(b), strict=True))
    no_loss = all(
        not a["verdict"][key] or b["verdict"][key]
        for key in ("depth_variation_passed", "maximum_displacement_error_passed")
    )
    return reduced and no_loss


def validate_verdict(values, subset, verdict):
    reference = comparison.load_reference(REFERENCE)
    samples = dict(zip(comparison.DEPTHS, values[::2, subset], strict=True))
    actual = comparison.displacement_metrics(reference["displacement_xz_m"], samples)
    actual.pop("displacement_sample_relative_L2_limit")
    require(set(actual) == set(verdict), "incomplete assessment")
    for k, v in actual.items():
        saved = verdict[k]
        if isinstance(v, dict):
            require(set(v) == set(saved), "wrong depths")
            for d, r in v.items():
                require(
                    np.isclose(saved[d], r, atol=1e-15, rtol=1e-12),
                    "changed depth score",
                )
        elif type(v) is float:
            require(np.isclose(saved, v, atol=1e-15, rtol=1e-12), "changed error")
        else:
            require(type(saved) is type(v) and saved == v, "changed verdict")


def render(data):
    template = TEMPLATE.read_text(encoding="utf8")
    require(template.count("@@DATA@@") == 1, "invalid template")
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False).replace(
        "<", "\\u003c"
    )
    return template.replace("@@DATA@@", START + payload + END).encode()


def embedded(path):
    content = path.read_bytes()
    data = json.loads(content.split(START.encode(), 1)[1].split(END.encode(), 1)[0])
    grid, fixed, subset, site = geometry()
    require(
        all(data[k] == v for k, v in site.items())
        and data["pairs"] == match(data["cases"])
        and data["improvement"] == improvement(data["cases"]),
        "different site map or pairing",
    )
    for case in data["cases"]:
        require(
            (case["verdict"] is not None)
            == data["complete"]
            == (case["frames"][-1]["progress"] == 1),
            "inconsistent completion",
        )
        for frame in case["frames"]:
            values = unpack(frame)
            full = frame["progress"] == 1
            require(
                (frame["generation"] is None) == full
                and frame["accepted"][-1] == frame["progress"]
                and (full or len(frame["accepted"]) == 8 * frame["generation"])
                and 0 <= frame["force"] <= 1e-8,
                "invalid load or acceptance",
            )
            if full:
                validate_verdict(values, subset, case["verdict"])
            require(np.all(values[fixed[grid]] == 0), "changed restraint")
            stats = evaluate(values, subset)
            require(
                all(frame[k] == v for k, v in stats.items()),
                "different measured spread",
            )
    require(render(data) == content, "different browser report")
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("straight", "mirror"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--through", type=int, required=True)
    cli.add_argument("--final", action="store_true")
    cli.add_argument("--output", type=Path, default=PAGE)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    if not __debug__ or args.through < 1:
        raise ValueError("assertions and a checkpoint required")
    data = collect(args.straight, args.mirror, args.through, args.final)
    for row in data["pairs"]:
        print(row["progress"], row["same_history"], row["max_change_mm"])
    if args.check:
        require(embedded(args.output) == data, "different replay")
    else:
        with args.output.open("xb") as out:
            out.write(render(data))
