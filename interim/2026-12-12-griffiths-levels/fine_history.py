"""Build a verified offline history of fine slope displacements and plastic zones."""

import argparse
import base64
import hashlib
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from audit_level import HERE, sha
from audit_managed import require
from fine_check import positions, spread
from fine_half import FINE_MESH, encode, geometry, validate
from half_force import Assembly, mapping, reflect
from half_path import frame
from retain import check_stages
from secant_path import read, read_snapshot
from slope_section import read_failed, read_final

PAGE = HERE / "fine-section.html"
TEMPLATE = HERE / "fine-section.template.html"
BEGIN = '<script id="measured" type="application/json">'
END = "</script>"
SHAPES = {"displacement_m": (3, 3321, 2), "materials": (1600, 5)}


def pack(values):
    raw = np.asarray(values, dtype="<f8").tobytes()
    return {
        "sha256": hashlib.sha256(raw).hexdigest(),
        "data": base64.b64encode(raw).decode("ascii"),
    }


def unpack(item, name):
    field = item[name]
    raw = base64.b64decode(field["data"], validate=True)
    require(
        hashlib.sha256(raw).hexdigest() == field["sha256"], "different field digest"
    )
    values = np.frombuffer(raw, dtype="<f8").reshape(SHAPES[name])
    require(np.isfinite(values).all(), "nonfinite field")
    return values


def layout(mesh):
    _, grid, sites, xz = positions(mesh)
    # Each extruded triangle comprises three tetrahedra. Locate its three
    # front vertices explicitly, keeping the original integration point order.
    xyz = np.asarray(mesh["nodes"])
    ids = np.full(len(xyz), -1)
    for p in grid:
        ids[p] = np.arange(len(xz))
    blocks = np.array(mesh["tetrahedra"][:4800]).reshape(1600, 3, 4)
    faces = []
    for block in blocks:
        pts = np.unique(block)
        face = ids[pts[xyz[pts, 1] == 0]]
        require(
            len(pts) == 6
            and len(face) == 3
            and np.array_equal(np.sort(face), np.unique(ids[pts])),
            "unexpected prism geometry",
        )
        faces.append(face)
    faces = np.array(faces)
    edges = xz[faces[:, 1:]] - xz[faces[:, :1]]
    volumes = np.abs(np.linalg.det(edges)) * 0.25
    require(
        np.all(volumes > 0) and abs(volumes.sum() - 110) < 1e-10,
        "different front volume",
    )
    numbers = np.zeros(len(xz), int)
    numbers[sites] = np.arange(1, len(sites) + 1)
    return grid, {
        "xz": xz.tolist(),
        "reference": numbers.tolist(),
        "faces": faces.tolist(),
        "volume_m3": volumes.tolist(),
    }


def aggregate(eq, work, weights):
    require(
        eq.shape == work.shape == weights.shape
        and eq.ndim == 2
        and eq.shape[1] == 27
        and len(eq) % 3 == 0
        and np.all(weights > 0)
        and np.isfinite(eq).all()
        and np.isfinite(work).all()
        and np.isfinite(weights).all()
        and np.all(eq >= 0)
        and (work >= -1e-9).all(),
        "invalid material history",
    )
    e, w, v = [m.reshape(-1, 81) for m in (eq, work, weights)]
    mass = v.sum(axis=1)

    def avg(m):
        return (v * m).sum(axis=1) / mass

    return np.column_stack(
        (avg(e), e.max(axis=1), avg(e > 0), avg(w), (e > 0).sum(axis=1))
    )


def totals(data, volumes):
    avg, high, fraction, work, count = data.T
    require(
        np.all((0 <= avg) & (avg <= high + 1e-15))
        and np.all((fraction >= 0) & (fraction <= 1))
        and np.all((count == np.floor(count)) & (count >= 0) & (count <= 81))
        and np.all((count > 0) == (fraction > 0))
        and np.all((high > 0) == (count > 0))
        and np.all(work >= -1e-9),
        "invalid prism statistics",
    )
    return {
        "positive": int(count.sum()),
        "volume_fraction": float((fraction * volumes).sum() / volumes.sum()),
        "mean_strain": float((avg * volumes).sum() / volumes.sum()),
        "peak_strain": float(high.max()),
        "work_kn_m": float((work * volumes).sum()),
    }


def audit_path(i, last):
    return HERE / ("fine-half-end.json" if last else f"fine-half-{i}.json")


def build(job, through, terminal=False):
    require(__debug__ and through >= 1, "snapshots required")
    job = job.resolve(strict=True)
    meta = validate(job, FINE_MESH)
    half, full = geometry()
    grid, plan = layout(full)
    ground = read(job / "inputs/ground.json")
    small, large = Assembly(half, ground), Assembly(full, ground)
    layers = mapping(small, large)
    weights = small.weights
    vols = np.array(plan["volume_m3"])
    np.testing.assert_allclose(
        weights.reshape(1600, 81).sum(axis=1), vols, rtol=1e-12, atol=1e-15
    )
    result = {
        **plan,
        "job_id": meta["job_id"],
        "frames": [],
        "terminal": terminal,
        "through": through,
    }
    history = []
    last_eq = None
    for i in range(1, through + 1 + int(terminal)):
        last = i > through
        report = audit_path(i, last)
        ref = read(report)
        if last:
            reader = (
                read_final
                if ref["front"]["source"]["generation"] == "final"
                else read_failed
            )
            rec, run = reader(job, meta)
        else:
            store = job.with_name(job.name + "-snapshots") / f"generation-{i}"
            require(read(store / "job.json") == meta, "different job")
            rec, run = read_snapshot(store, meta)
            require(rec["generation"] == i, "wrong checkpoint")
        summary, fields = frame(small, run, rec, history, meta["binding"]["identity"])
        history = run["geostatic"]["attempts"]
        del run
        require(summary == ref["front"], "different accepted history")
        projection = reflect(fields, layers)
        require(
            large.equilibrium(projection, summary["progress"])
            == ref["reflected_assembly"],
            "different equilibrium",
        )
        values = projection["u"][grid][:, :, [0, 2]]
        require(np.array_equal(values, values[::-1]), "asymmetric reflection")
        eq = fields["eq"]
        if last_eq is not None:
            require(np.all(eq >= last_eq), "accumulated strain decreased")
        last_eq = eq
        mats = aggregate(eq, fields["work"], weights)
        stats = totals(mats, vols)
        item = {
            "audit_sha256": sha(report),
            "progress": summary["progress"],
            "source": rec["generation"],
            "force": summary["measured"]["relative_force"],
            "reflected_force": ref["reflected_assembly"]["relative_force"],
            "accepted": len(summary["accepted"]),
            "rejected": len(summary["rejected"]),
            "stats": stats,
            "materials": pack(mats),
            "displacement_m": pack(values[:3]),
        }
        result["frames"].append(item)
        print(i, item["progress"], stats, flush=True)
    require(validate(job, FINE_MESH) == meta, "changed input data")
    validate_page(result, full)
    return result


def validate_page(data, full=None):
    if full is None:
        full = geometry()[1]
    grid, plan = layout(full)
    require(all(data[k] == v for k, v in plan.items()), "different grid")
    volumes = np.asarray(plan["volume_m3"])
    frames = data["frames"]
    require(
        type(data["terminal"]) is bool
        and type(data["through"]) is int
        and data["through"] > 0
        and len(frames) == data["through"] + int(data["terminal"]),
        "unexpected sequence",
    )
    before = None
    full_hash = hashlib.sha256(encode(full)).hexdigest()
    prev = None
    for i, item in enumerate(frames, 1):
        last = i > data["through"]
        path = audit_path(i, last)
        ref = read(path)
        state = ref["front"]
        source = state["source"]
        require(
            item["audit_sha256"] == sha(path)
            and ref["job_id"] == data["job_id"]
            and ref["front_mesh_sha256"] == FINE_MESH
            and ref["reflected_mesh_sha256"] == full_hash
            and ref["independent_full_width_solve"] is False
            and ref["benchmark_verdict"] is None,
            "different audit source",
        )
        require(
            source["generation"] == item["source"]
            and (
                (last and item["source"] in ("final", "stopped"))
                or (
                    not last
                    and item["source"] == i
                    and source["job_id"] == data["job_id"]
                    and item["accepted"] == 8 * i
                )
            )
            and item["progress"] == state["progress"] == state["accepted"][-1]
            and item["accepted"] == len(state["accepted"])
            and item["rejected"] == len(state["rejected"])
            and item["force"] == state["measured"]["relative_force"] <= 1e-8
            and item["reflected_force"] == ref["reflected_assembly"]["relative_force"],
            "changed checkpoint metadata",
        )
        if before is not None:
            require(
                state["progress"] >= before["progress"]
                and (
                    state["progress"] > before["progress"]
                    or item["source"] == "stopped"
                )
                and all(
                    state[k][: len(before[k])] == before[k]
                    for k in ("accepted", "rejected")
                ),
                "discontinuous history",
            )
        before = state
        if item["source"] == "final":
            check_stages(ref["front_verification"], 4800)
        values = unpack(item, "displacement_m")
        field = np.zeros((16605, 3))
        field[grid[:, :, None], [0, 2]] = values[[0, 1, 2, 1, 0]]
        for k, ids in (("fixed_x", 0), ("fixed_z", 2)):
            require(np.all(field[full["node_sets"][k], ids] == 0), "restraint changed")
        metrics = spread(
            full,
            field,
            item["source"] == "final" and ref["reflected_assembly"]["force_passed"],
        )
        require(
            all(ref[k] == v for k, v in metrics.items()), "changed displacement audit"
        )
        mat = unpack(item, "materials")
        require(totals(mat, volumes) == item["stats"], "different plastic-zone totals")
        if prev is not None:
            require(
                np.all(mat[:, [0, 1, 2, 4]] >= prev[:, [0, 1, 2, 4]]),
                "plastic zone went backwards",
            )
        prev = mat
    return data


def render(data):
    html = TEMPLATE.read_text(encoding="utf8")
    require(html.count("@@DATA@@") == 1, "bad template")
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False).replace(
        "<", "\\u003c"
    )
    return html.replace("@@DATA@@", BEGIN + payload + END).encode()


def embedded(path):
    raw = path.read_bytes()
    data = json.loads(raw.split(BEGIN.encode(), 1)[1].split(END.encode(), 1)[0])
    require(render(data) == raw, "changed report")
    return validate_page(data)


def extend(path, data):
    """Install an independently rebuilt, strictly longer copy of the same history."""
    require(not path.is_symlink(), "unexpected report link")
    old = embedded(path)
    count = old["through"]
    prefix = {
        **data,
        "frames": data["frames"][:count],
        "through": count,
        "terminal": False,
    }
    require(len(data["frames"]) > count and old == prefix, "different history prefix")
    raw = render(data)
    with NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        pending = Path(stream.name)
    try:
        pending.write_bytes(raw)
        require(embedded(pending) == data, "different new page")
        require(path.read_bytes() == render(old), "page changed while building")
        pending.replace(path)
    finally:
        pending.unlink(missing_ok=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("--through", type=int, required=True)
    cli.add_argument("--terminal", action="store_true")
    cli.add_argument("--output", type=Path, default=PAGE)
    action = cli.add_mutually_exclusive_group()
    action.add_argument("--check", action="store_true")
    action.add_argument("--extend", action="store_true")
    args = cli.parse_args()
    data = build(args.job, args.through, args.terminal)
    if args.check:
        require(embedded(args.output) == data, "different report")
    elif args.extend:
        extend(args.output, data)
    else:
        with args.output.open("xb") as stream:
            stream.write(render(data))
