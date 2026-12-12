"""Check HTML and re-read VTU against owner-based point lookups on real runs."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import tempfile

import meshio
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
import joint_birth_io
import export_joint_review as review


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compare(directory, solver):
    src = directory / "run.json"
    mesh = directory / "mesh.json"
    original = sha(src)
    run = json.loads(src.read_bytes())
    if (
        not run["complete"]
        or run["schema"] != "soil-fem-stage-result/15"
        or run["provenance"]["solver_binary_sha256"] != sha(solver)
    ):
        raise ValueError("completed schema-15 result from this solver required")
    layout = run["joint_integration_points"]
    frames = run["frames"]
    totals = dict(tied=0, inactive=0, open=0, slip=0, stick=0)
    with tempfile.TemporaryDirectory() as d:
        html = Path(d) / "review.html"
        vtu = Path(d) / "vtu"
        review.export(src, html, mesh, solver)
        text = html.read_text(encoding="utf-8")
        page = json.loads(
            text.split('id="source" type="application/json">')[1].split("</script>")[0]
        )
        joint_birth_io.export(mesh, src, vtu)
        for n, (frame, shown) in enumerate(zip(frames, page["frames"], strict=True)):
            fields = meshio.read(vtu / f"joints-{n:03}.vtu").point_data
            owners = frame["state"]["active_elements"]
            joints = frame["state"]["joints"]
            saved = json.loads((vtu / f"joint-generations-{n:03}.json").read_bytes())
            if saved != joints["lifecycle"] or shown["name"] != frame["name"]:
                raise ValueError("stage or raw archive differs")
            for i, (row, point, display) in enumerate(
                zip(layout, joints["points"], shown["values"], strict=True)
            ):
                # Determine the applicable entry without trusting its storage index.
                pair = (row["owner_a"], row["owner_b"])
                (entry,) = [
                    e
                    for e in saved
                    if e["joint_id"] == row["joint_id"]
                    and (
                        not e.get("region")
                        or (
                            e["region"]["owner_a"],
                            e["region"]["owner_b"],
                            e["region"]["face_index"],
                        )
                        == (*pair, row["face_index"])
                    )
                ]
                alive = all(owners[idx] for idx in pair)
                active = entry["active"] and alive
                tied = entry["tied"] and alive
                status = point["status"] if active else "tied" if tied else "inactive"
                totals[status] += 1
                if (
                    int(fields["joint_generation"][i]) != entry["generation"]
                    or int(fields["joint_prebirth_tied"][i]) != int(tied)
                    or int(fields["active"][i]) != int(active)
                    or display.get("generation", 0) != entry["generation"]
                    or display["status"] != status
                ):
                    raise ValueError("incorrect displayed generation, tie or activity")
                if active:
                    for key, name, factor in [
                        ("normal_pressure_kpa", "pressure", 1.0),
                        ("opening_m", "opening", 1000.0),
                        ("gap_m", "gap", 1000.0),
                        ("accumulated_plastic_slip_m", "slip", 1000.0),
                    ]:
                        if display[name] != float(fields[key][i]) * factor:
                            raise ValueError(name + " differs from VTU")
                    np.testing.assert_allclose(
                        display["shear"],
                        np.linalg.norm(fields["shear_traction_kpa"][i]),
                        rtol=1e-13,
                    )
                    if page["wet"]:
                        if (
                            display["water"] != fields["physical_pore_pressure_kpa"][i]
                            or display["total"]
                            != fields["total_normal_pressure_kpa"][i]
                        ):
                            raise ValueError("water field differs from VTU")
                elif set(display) & {
                    "water",
                    "pressure",
                    "opening",
                    "gap",
                    "slip",
                    "total",
                    "shear",
                    "limit",
                }:
                    raise ValueError("inactive point included in physical values")
        if page["sha256"] != original or sha(src) != original:
            raise ValueError("result changed during export")
    return dict(
        case=directory.name,
        result_sha256=original,
        mesh_sha256=run["provenance"]["mesh_sha256"],
        frames=len(frames),
        points=len(layout),
        wet=page["wet"],
        status_counts=totals,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to enable VTU assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("solver", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("folders", nargs="+", type=Path)
    args = cli.parse_args()
    digest = sha(args.solver)
    rows = [compare(d, args.solver) for d in sorted(args.folders, key=lambda x: x.name)]
    if sha(args.solver) != digest or len({r["case"] for r in rows}) != len(rows):
        raise ValueError("solver changed or duplicate case")
    report = dict(
        schema="joint-birth-display-comparison/1",
        mechanical_verification_performed=False,
        solver_sha256=digest,
        cases=len(rows),
        frames=sum(r["frames"] for r in rows),
        point_frames=sum(r["frames"] * r["points"] for r in rows),
        runs=rows,
    )
    with args.output.open("x", encoding="utf8", newline="\n") as f:
        print(json.dumps(report, indent=2, allow_nan=False), file=f)
    print(report["cases"], report["frames"], report["point_frames"])
