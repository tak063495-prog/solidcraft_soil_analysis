"""Inspect accepted equilibrium snapshots in a one-layer, straight Tet10 slope."""

import argparse
import hashlib
import json
import re
import sys
from itertools import product
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from export_stage_diagnostics import job_data, job_header
from export_stage_section import EDGES, geometry, require

# Pin the rendering code and its companion template for the whole recording.
# A long-running watcher can span an upgrade of the checkout.
TEMPLATE = Path(__file__).with_suffix(".html").read_text(encoding="utf8")
LABELS = (
    "elastic",
    "shear_face",
    "compression_edge",
    "extension_edge",
    "shear_apex",
    "tension_face",
    "tension_edge",
    "tension_apex",
    "mixed",
)


def compact(obj):
    return json.dumps(obj, ensure_ascii=False, allow_nan=False, separators=(",", ":"))


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def verified_job(raw, mesh_digest):
    job = json.loads(raw)
    binding = job["binding"]
    require(
        job["schema"] == "soil-fem-stages-job/1"
        and sha(compact(binding).encode()) == job["job_id"],
        "job binding mismatch",
    )
    files = binding["files_sha256"]
    require(
        files["inputs/mesh.json"] == mesh_digest
        and files["solver/soil-fem-3d.exe"]
        == binding["identity"]["solver_binary_sha256"],
        "mesh or solver mismatch",
    )
    require(
        binding["parent_job_id"] is None
        and type(binding["checkpoint_interval"]) is int
        and binding["checkpoint_interval"] > 0,
        "expected periodic recovery of an original job",
    )
    return job


def read_snapshot(folder, job, archive=None):
    pointer = folder / "recovery.json"
    before = pointer.read_bytes()
    rec = json.loads(before)
    gen = rec["generation"]
    require(
        rec["schema"] == "soil-fem-stages-recovery/1"
        and rec["job_id"] == job["job_id"]
        and type(gen) is int
        and gen > 0
        and rec["checkpoint"] == f"recovery-checkpoint-{gen % 2}.json",
        "unexpected recovery slot",
    )
    # Never hold a file handle while parsing a large checkpoint. A changed
    # pointer is a retry, not evidence that an older slot is still consistent.
    raw = (folder / rec["checkpoint"]).read_bytes()
    require(
        before == pointer.read_bytes(), "recovery changed while reading, retry export"
    )
    require(sha(raw) == rec["checkpoint_sha256"], "checkpoint digest mismatch")
    state = json.loads(raw)
    identity = job["binding"]["identity"]
    run = state["run"]
    require(
        state["schema"] == "soil-fem-checkpoint/1"
        and state["identity"] == run["provenance"] == identity
        and re.fullmatch("[0-9a-f]{64}", rec["run_sha256"])
        and state["run_sha256"] == rec["run_sha256"],
        "unmatched checkpoint identity",
    )
    if archive is not None:
        archive["recovery.json"] = before
        archive[rec["checkpoint"]] = raw
    return rec, run


def read_final(folder, job):
    """Bind the full-gravity state to the terminal job, not to a periodic slot."""
    return read_terminal(folder, job, stopped=False)


def read_failed(folder, job):
    """Use the state before the terminal rejection, never the failed trial."""
    return read_terminal(folder, job, stopped=True)


def read_terminal(folder, job, *, stopped):
    binding, status = job_header(folder)
    artifact = "incomplete.json" if stopped else "result.json"
    require(
        job["binding"] == binding
        and job["job_id"] == status["job_id"]
        and status["state"] == ("failed" if stopped else "succeeded")
        and status["artifact"] == artifact,
        "expected a failed job from the same series"
        if stopped
        else "expected a completed job from the same series",
    )
    evidence = job_data(folder)
    log = evidence["job"]
    phase = evidence["phases"][0]
    require(
        evidence["status"] == ("incomplete" if stopped else "complete")
        and log["id"] == job["job_id"]
        and log["inherited"] == 0
        and phase["kind"] == "geostatic"
        and phase["finished"] is (not stopped)
        and (0 < phase["progress"] < 1 if stopped else phase["progress"] == 1),
        "missing terminal geostatic evidence",
    )
    if stopped:
        require(
            status["reason"] == evidence["failure"]
            and status["last_progress"]["kind"] == "rejected"
            and status["last_progress"]["progress"] == phase["trials"][-1]["target"],
            "missing terminal rejection",
        )
    raw = (folder / artifact).read_bytes()
    digest = sha(raw)
    require(
        digest == status["artifact_sha256"] == evidence["sha256"]
        and sha((folder / "progress.jsonl").read_bytes()) == log["sha256"]
        and job_header(folder) == (binding, status),
        "changed final job",
    )
    run = json.loads(raw)
    require(run["provenance"] == binding["identity"], "different final solver")
    return {
        "generation": "stopped" if stopped else "final",
        "accepted": phase["accepted"],
        "result_sha256": digest,
        "progress_sha256": log["sha256"],
    }, run


def section(mesh):
    xyz, cells = geometry(mesh)
    require(
        cells.shape[1] == 10 and mesh["quadrature_order"] == 3, "expected order-3 Tet10"
    )
    lower, upper = np.min(xyz[:, 1]), np.max(xyz[:, 1])
    require(upper > lower, "empty Y extent")
    corners = xyz[cells[:, :4]]
    require(
        np.all(np.isin(corners[:, :, 1], [lower, upper])), "expected one layer along Y"
    )
    volumes = np.abs(np.linalg.det(corners[:, 1:] - corners[:, :1])) / 6
    # All intersections of the middle plane with a corner edge coincide
    # with actual quadratic nodes. Retain the node IDs for exact U vectors.
    polygons = []
    area = 0.0
    for row in cells:
        ids = [
            int(row[4 + j])
            for j, (a, b) in enumerate(EDGES)
            if xyz[row[a], 1] != xyz[row[b], 1]
        ]
        pts = xyz[ids][:, [0, 2]]
        center = pts.mean(axis=0)
        order = np.argsort(np.arctan2(pts[:, 1] - center[1], pts[:, 0] - center[0]))
        x, z = (pts[order] - center).T
        part = float((x @ np.roll(z, -1) - z @ np.roll(x, -1)) / 2)
        require(len(ids) in (3, 4) and part > 0, "invalid mid-plane polygon")
        polygons.append([ids[i] for i in order])
        area += part
    nodes = sorted({i for row in polygons for i in row})
    return (
        xyz,
        corners,
        volumes,
        nodes,
        {
            "y_m": float((lower + upper) / 2),
            "area_m2": area,
            "nodes": [[i, float(xyz[i, 0]), float(xyz[i, 2])] for i in nodes],
            "polygons": polygons,
        },
    )


def checked_history(
    run, count, previous, *, final=False, stopped=False, after_gravity=False
):
    geo = run["geostatic"]
    state = geo["last_committed"]
    require(
        run["schema"] == "soil-fem-stage-result/4" and state["stage_index"] == 0,
        "expected a geostatic state",
    )
    if after_gravity:
        # A periodic save may fall immediately after geostatic convergence
        # or inside the next stage. It is never a completed stage result.
        require(
            not final
            and not stopped
            and run["complete"] is False
            and run["failure_reason"] == "checkpoint_requested"
            and geo["failure_reason"] in (None, "checkpoint_requested")
            and len(run["frames"]) == 1,
            "expected a checkpoint after gravity",
        )
    if final or after_gravity:
        require(
            (
                after_gravity
                or (
                    run["complete"] is True
                    and run["failure_reason"] is geo["failure_reason"] is None
                )
            )
            and geo["complete"] is True
            and run["frames"]
            and run["frames"][0]["name"] == "initial_equilibrated"
            and run["reference_displacement_m"] == state["displacement_m"]
            and all(
                run["frames"][0]["state"][k] == state[k]
                for k in ("displacement_m", "material_states", "active_elements")
            )
            and 0
            <= geo["final_relative_physical_force_residual"]
            <= run["case"]["settings"]["relative_force_tolerance"],
            "expected the completed initial equilibrium before further stages",
        )
    else:
        require(
            run["complete"] is False
            and run["failure_reason"] == geo["failure_reason"]
            and isinstance(run["failure_reason"], str)
            and run["failure_reason"]
            and (run["failure_reason"] != "checkpoint_requested") == stopped
            and not run["frames"]
            and not run["attempts"]
            and geo["complete"] is False
            and run["last_committed"] == state,
            "expected an unfinished geostatic checkpoint",
        )
    rows = geo["attempts"]
    require(
        len(rows) > len(previous) and rows[: len(previous)] == previous,
        "saved histories are not successive prefixes",
    )
    fraction = accepted = 0
    for a in rows:
        require(
            a["stage"] == "geostatic_equilibration"
            and a["progress_from"] == fraction
            and fraction < a["progress_to"] <= 1
            and type(a["accepted"]) is bool,
            "broken trial sequence",
        )
        if a["accepted"]:
            accepted += 1
            last_start = fraction
            fraction = a["progress_to"]
            require(
                0
                <= a["relative_force_residual"]
                <= run["case"]["settings"]["relative_force_tolerance"],
                "invalid accepted residual",
            )
        else:
            require(
                a["committed_state_unchanged_on_rejection"] is True,
                "changed on rejection",
            )
    require(
        rows[-1]["accepted"] is (not stopped)
        and accepted == count
        and (fraction == 1 if final or after_gravity else 0 < fraction < 1)
        and state["stage_progress"] == geo["progress"] == fraction,
        "unmatched saved progress",
    )
    enabled = run["case"]["settings"].get("geostatic_secant", False)
    point = geo.get("secant_previous")
    require(
        type(enabled) is bool
        and (enabled and not (final or after_gravity)) == (point is not None),
        "missing or unexpected geostatic prediction history",
    )
    if enabled and not (final or after_gravity):
        require(
            isinstance(point, dict)
            and set(point) == {"progress", "displacement_m"}
            and type(point["progress"]) in (int, float)
            and point["progress"] == last_start,
            "wrong previous geostatic progress",
        )
        array(point["displacement_m"], (len(state["displacement_m"]), 3))
        require(
            point["progress"] != 0
            or point["displacement_m"] == geo["seed"]["displacement_m"],
            "wrong prediction origin at the first acceptance",
        )
    return rows


def array(raw, shape):
    arr = np.asarray(raw)
    require(
        arr.shape == shape and arr.dtype.kind in "iuf" and np.isfinite(arr).all(),
        "invalid numeric field",
    )
    return arr.astype(float, copy=False)


def volume_rule():
    """Rebuild the order and weights of the reference Tet10 integration rule."""

    def gauss(alpha):
        i = np.arange(1, 3, dtype=float)
        t = 2 * i + alpha
        d = np.r_[-alpha / (alpha + 2), -(alpha**2) / (t * (t + 2))]
        e = 2 * i * (i + alpha) / (t * np.sqrt(t * t - 1))
        x, v = np.linalg.eigh(np.diag(d) + np.diag(e, 1) + np.diag(e, -1))
        return list(zip((x + 1) / 2, v[0] ** 2 / (1 + alpha), strict=True))

    return np.asarray(
        [
            [u, (1 - u) * v, (1 - u) * (1 - v) * z, 6 * a * b * c]
            for (u, a), (v, b), (z, c) in product(gauss(2), gauss(1), gauss(0))
        ]
    )


def quadrature(points, volumes, corners):
    size = len(volumes) * 27
    require(
        len(points) == size
        and all(
            type(v["element_index"]) is int
            and type(v["local_index"]) is int
            and (v["element_index"], v["local_index"]) == divmod(i, 27)
            for i, v in enumerate(points)
        ),
        "unexpected material point order",
    )
    w = array([p["weight_m3"] for p in points], (size,)).reshape(-1, 27)
    rule = volume_rule()
    pos = array([p["position_m"] for p in points], (size, 3)).reshape(-1, 27, 3)
    expected = corners[:, :1] + rule[:, :3] @ (corners[:, 1:] - corners[:, :1])
    require(
        np.allclose(expected, pos, rtol=1e-11, atol=1e-11),
        "inconsistent integration coordinates",
    )
    require(
        np.all(w > 0)
        and np.allclose(w, volumes[:, None] * rule[:, 3], rtol=1e-11, atol=0),
        "inconsistent integration volumes",
    )
    return w


def point_fields(state, n):
    require(
        len(state["active_elements"]) == n
        and all(x is True for x in state["active_elements"]),
        "all cells must be active",
    )
    materials = state["material_states"]
    strain = array(
        [p["equivalent_plastic_strain"] for p in materials], (n * 27,)
    ).reshape(n, 27)
    require(np.all(strain >= 0), "negative plastic strain")
    return materials, strain


def node_peak(xyz, u):
    norm = np.linalg.norm(u, axis=1)
    i = int(norm.argmax())
    return {
        "node": i,
        "xyz_m": xyz[i].tolist(),
        "vector_mm": u[i].tolist(),
        "norm_mm": float(norm[i]),
    }


def summarize(rec, run, job, xyz, corners, volumes, nodes, previous):
    gen = rec["generation"]
    final = gen == "final"
    stopped = gen == "stopped"
    count = (
        rec["accepted"]
        if final or stopped
        else gen * job["binding"]["checkpoint_interval"]
    )
    attempts = checked_history(
        run,
        count,
        previous["attempts"] if previous else [],
        final=final,
        stopped=stopped,
    )
    state = run["geostatic"]["last_committed"]
    seed = run["geostatic"]["seed"]
    n = len(volumes)
    points = run["integration_points"]
    w = quadrature(points, volumes, corners)
    materials, strain = point_fields(state, n)
    _, initial = point_fields(seed, n)
    u0 = array(seed["displacement_m"], xyz.shape)
    u = (array(state["displacement_m"], xyz.shape) - u0) * 1000
    fraction = state["stage_progress"]
    start = 0.0
    start_strain = initial
    start_u = np.zeros_like(u)
    if previous:
        require(
            type(previous["generation"]) is int
            and (final or stopped or gen > previous["generation"])
            and np.array_equal(initial, previous["initial"])
            and np.array_equal(u0, previous["u0"])
            and np.array_equal(w, previous["w"]),
            "changed reference state",
        )
        start, start_strain, start_u = (
            previous["progress"],
            previous["strain"],
            previous["u"],
        )
    require(
        fraction > start,
        "no additional accepted step, use --through with an earlier generation",
    )
    change = strain - start_strain
    require(np.all(change >= 0), "decreasing equivalent plastic strain")
    per_percent = 1 / (100 * (fraction - start))
    stress = array(
        [v["effective_stress_compression_positive_kpa"] for v in materials], (n * 27, 6)
    )
    mean = stress[:, :3].mean(axis=1).reshape(n, 27)
    active = np.asarray([LABELS.index(v["last_return"]) for v in materials]).reshape(
        n, 27
    )
    summary = {}
    for name, field, scale in (("peak", strain, 1), ("growth", change, per_percent)):
        i = int(field.argmax())
        pos = array(points[i]["position_m"], (3,))
        summary[name] = {
            "element": i // 27,
            "local": i % 27,
            "point": i,
            "xyz_m": pos.tolist(),
            "value": float(field.flat[i] * scale),
            "mean": float(np.sum(w * field) * scale / np.sum(w)),
        }
    if stopped:
        identity = {
            "sha256": rec["result_sha256"],
            "progress_sha256": rec["progress_sha256"],
            "failed_target": attempts[-1]["progress_to"],
            "failure_reason": run["failure_reason"],
        }
    elif final:
        identity = {
            "sha256": rec["result_sha256"],
            "progress_sha256": rec["progress_sha256"],
            "physical_residual": run["geostatic"][
                "final_relative_physical_force_residual"
            ],
        }
    else:
        identity = {"sha256": rec["checkpoint_sha256"], "run_sha256": rec["run_sha256"]}
    summary.update(
        generation=gen,
        **identity,
        progress=fraction,
        from_progress=start,
        accepted=count,
        rejected=len(attempts) - count,
        residual=next(
            a["relative_force_residual"] for a in reversed(attempts) if a["accepted"]
        ),
        accepted_newton=sum(a["newton_iterations"] for a in attempts if a["accepted"]),
        accepted_linear_iterations=sum(
            s["iterations"]
            for a in attempts
            if a["accepted"]
            for s in a["linear_solves"]
        ),
        displacement=node_peak(xyz, u),
        displacement_growth=node_peak(xyz, (u - start_u) * per_percent),
        return_counts={
            k: int(np.count_nonzero(active == i)) for i, k in enumerate(LABELS)
        },
        points=n * 27,
        plastic_points=int(np.count_nonzero(strain > 0)),
        growth_points=int(np.count_nonzero(change > 0)),
        nonelastic_fraction_volume=float(w[active != 0].sum() / w.sum()),
        active_fraction_volume=float(w[change > 0].sum() / w.sum()),
    )
    fields = np.column_stack(
        [
            strain.max(axis=1) * 1e6,
            change.max(axis=1) * per_percent * 1e6,
            np.count_nonzero(active, axis=1),
            np.sum(mean * w, axis=1) / w.sum(axis=1),
        ]
    )
    frame = {
        "summary": summary,
        "fields": fields.tolist(),
        "vectors": u[nodes][:, [0, 2]].tolist(),
    }
    history = {
        "generation": gen,
        "progress": fraction,
        "strain": strain,
        "initial": initial,
        "u0": u0,
        "u": u,
        "w": w,
        "attempts": attempts,
    }
    return frame, history


class Sections:
    """Accumulate accepted frames, keeping just the last material history."""

    def __init__(self, mesh_path):
        raw = mesh_path.read_bytes()
        self.mesh_digest = sha(raw)
        self.xyz, self.corners, self.volumes, self.nodes, self.view = section(
            json.loads(raw)
        )
        self.frames = []
        self.previous = self.job = None

    def add(self, job, rec, run):
        require(self.job is None or job == self.job, "different job")
        frame, history = summarize(
            rec,
            run,
            job,
            self.xyz,
            self.corners,
            self.volumes,
            self.nodes,
            self.previous,
        )
        self.job, self.previous = job, history
        self.frames.append(frame)

    def data(self):
        require(self.frames, "missing checkpoints")
        info = {
            "schema": "soil-fem-slope-snapshot/3"
            if self.previous["generation"] == "stopped"
            else "soil-fem-slope-snapshot/2"
            if self.previous["generation"] == "final"
            else "soil-fem-slope-snapshot/1",
            "job_id": self.job["job_id"],
            "mesh_sha256": self.mesh_digest,
            "nodes": len(self.xyz),
            "elements": len(self.volumes),
            "volume_m3": float(self.volumes.sum()),
            "midpoint_nodes": len(self.nodes),
            "area_m2": self.view["area_m2"],
            "y_m": self.view["y_m"],
        }
        return {"info": info, "view": self.view, "frames": self.frames}


def collect(mesh_path, folders, archive=None):
    sections = Sections(mesh_path)
    for index, folder in enumerate(folders):
        keep = archive if index == len(folders) - 1 else None
        job_raw = (folder / "job.json").read_bytes()
        job = verified_job(job_raw, sections.mesh_digest)
        rec, run = read_snapshot(folder, job, keep)
        if keep is not None:
            keep["job.json"] = job_raw
        sections.add(job, rec, run)
        del run
    return sections.data()


def final_template(template, *, stopped=False):
    # Keep the base file usable by the original, single-placeholder viewer.
    label = '"第 "+s.generation+" 世代"'
    if stopped:
        condition = 's.generation==="stopped"?"停止前":'
        heading = "計算停止　全重力未達・精度判定は保留"
        detail = "「停止前」は最後に受理された状態です。棄却された試行は回数だけを示し、変位・ひずみ・残差には含めません。"
    else:
        condition = 's.generation==="final"?"全重力":'
        heading = "全重力までの記録　精度判定は別途実施"
        detail = "「全重力」は結果ファイルの初期釣合い完了時点です。後続工程の状態は含みません。"
    final = "(" + condition + label + ")"
    edits = [
        ("計算途中の保存値　精度判定は保留", heading, 1),
        ("初期釣合いの最終受理状態を表示しています。", detail, 1),
        ("<th>世代</th>", "<th>保存元</th>", 1),
        ("[s.generation,pct(", "[" + condition + "s.generation,pct(", 1),
        (label, final, 1),
        ('"第 "+s.generation+" 世代　', final + '+"　', 2),
    ]
    if stopped:
        edits.append(("最終相対力残差", "受理時の相対力残差", 1))
    for old, new, n in edits:
        require(template.count(old) == n, "invalid terminal section template")
        template = template.replace(old, new)
    return template


def render(data):
    schema = data.get("info", {}).get("schema")
    template = TEMPLATE
    if schema in ("soil-fem-slope-snapshot/2", "soil-fem-slope-snapshot/3"):
        template = final_template(
            TEMPLATE, stopped=schema == "soil-fem-slope-snapshot/3"
        )
    require(template.count("__SLOPE__") == 1, "invalid section template")
    return template.replace("__SLOPE__", compact(data).replace("<", "\\u003c"))


def validate_output(folders, output):
    require(
        not output.exists() and not output.is_symlink(),
        "output must be a new directory",
    )
    require(
        all(not output.resolve().is_relative_to(d.resolve()) for d in folders),
        "keep output outside source jobs",
    )


def write_view(output, data, archive=None):
    summary = {**data["info"], "snapshots": [v["summary"] for v in data["frames"]]}
    page = render(data)
    output.mkdir()
    if archive:
        saved = output / "saved-slot"
        saved.mkdir()
        for name, contents in archive.items():
            (saved / name).write_bytes(contents)
    (output / "index.html").write_text(page, encoding="utf8", newline="\n")
    (output / "snapshots.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )
    print(f"Exported {len(data['frames'])} accepted snapshots to {output}")


def export(mesh, folders, output, *, keep_last=False):
    validate_output(folders, output)
    archive = {} if keep_last else None
    data = collect(mesh, folders, archive)
    write_view(output, data, archive)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mesh", type=Path)
    cli.add_argument("output", type=Path, help="new directory outside the jobs")
    cli.add_argument(
        "--keep-last",
        action="store_true",
        help="copy last checked slot into output/saved-slot for later comparisons",
    )
    cli.add_argument(
        "folders", type=Path, nargs="+", help="jobs or copies, earliest first"
    )
    args = cli.parse_args()
    try:
        export(args.mesh, args.folders, args.output, keep_last=args.keep_last)
    except (ValueError, OSError, KeyError, IndexError, TypeError, OverflowError) as exc:
        cli.error(str(exc))
