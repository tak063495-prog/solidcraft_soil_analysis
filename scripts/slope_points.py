"""Follow the same integration points through retained slope checkpoints."""

import argparse
import math
from pathlib import Path

from slope_csv import PREFIX, load, write_rows
from slope_section import Sections, read_final, read_snapshot, require, verified_job


def selection(data, ids=None, elements=None):
    n = data["info"]["elements"]
    if ids is None and elements is None:
        return sorted(
            {
                f["summary"][key]["point"]
                for f in data["frames"]
                for key in ("peak", "growth")
            }
        )
    require(ids is None or elements is None, "choose point or element IDs")
    chosen = elements if ids is None else ids
    maximum = n if ids is None else n * 27
    require(
        chosen
        and len(set(chosen)) == len(chosen)
        and all(type(i) is int and 0 <= i < maximum for i in chosen),
        "unknown or duplicate ID",
    )
    if ids is not None:
        return sorted(ids)
    return [27 * i + j for i in sorted(elements) for j in range(27)]


def samples(mesh, folder, ids=None, elements=None, sources=None, final_job=None):
    data = load(folder)
    require(
        (final_job is not None)
        == (data["info"]["schema"] == "soil-fem-slope-snapshot/2"),
        "use --final-job only and always for a series including full gravity",
    )
    selected = selection(data, ids, elements)
    sources = [folder] if sources is None else sources
    sections = Sections(mesh)
    require(
        sections.mesh_digest == data["info"]["mesh_sha256"]
        and sections.view == data["view"],
        "different mesh",
    )
    yield PREFIX + [
        "point",
        "element",
        "local",
        "x_m",
        "y_m",
        "z_m",
        "weight_m3",
        "last_return",
        "mean_effective_compression_kpa",
        "eq_plastic_microstrain",
        "growth_microstrain_per_pct",
        "peak",
        "growth_peak",
    ]
    previous = None
    for frame in data["frames"]:
        saved = frame["summary"]
        if saved["generation"] == "final":
            job = sections.job
            rec, run = read_final(final_job, job)
        else:
            name = f"generation-{saved['generation']}"
            matches = [root / name for root in sources if (root / name).is_dir()]
            require(len(matches) == 1, f"missing or duplicate {name}")
            slot = matches[0]
            job = verified_job((slot / "job.json").read_bytes(), sections.mesh_digest)
            require(job["job_id"] == data["info"]["job_id"], "different job")
            rec, run = read_snapshot(slot, job)
            require(
                rec["checkpoint_sha256"] == saved["sha256"]
                and rec["run_sha256"] == saved["run_sha256"],
                "different checkpoint",
            )
        sections.add(job, rec, run)
        require(sections.frames[-1] == frame, "different reconstructed frame")
        if previous is None:
            previous = sections.previous["initial"].ravel()
        strain = sections.previous["strain"].ravel()
        scale = 1 / (100 * (saved["progress"] - saved["from_progress"]))
        material = run["geostatic"]["last_committed"]["material_states"]
        points = run["integration_points"]
        header = [saved[k] for k in PREFIX]
        for i in selected:
            p = points[i]
            m = material[i]
            mean = math.fsum(m["effective_stress_compression_positive_kpa"][:3]) / 3
            yield [
                *header,
                i,
                i // 27,
                i % 27,
                *p["position_m"],
                p["weight_m3"],
                m["last_return"],
                mean,
                float(strain[i]) * 1e6,
                float(strain[i] - previous[i]) * scale * 1e6,
                int(i == saved["peak"]["point"]),
                int(i == saved["growth"]["point"]),
            ]
        previous = strain
        del run, material, points
    require(sections.data() == data, "different reconstructed series")


def export(
    mesh,
    folder,
    path,
    *,
    ids=None,
    elements=None,
    sources=None,
    final_job=None,
    check=False,
):
    return write_rows(
        path, samples(mesh, folder, ids, elements, sources, final_job), check
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mesh", type=Path)
    cli.add_argument(
        "folder", type=Path, help="retained milestones including generation folders"
    )
    cli.add_argument("output", type=Path)
    group = cli.add_mutually_exclusive_group()
    group.add_argument(
        "--ids",
        type=int,
        nargs="+",
        help="integration point IDs, defaults to all recorded peaks",
    )
    group.add_argument(
        "--elements",
        type=int,
        nargs="+",
        help="all integration points in each selected element",
    )
    cli.add_argument(
        "--sources",
        type=Path,
        nargs="+",
        help="directories holding generation folders for a combined view",
    )
    cli.add_argument(
        "--final-job", type=Path, help="completed job used for the final frame"
    )
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    try:
        n = export(
            args.mesh,
            args.folder,
            args.output,
            ids=args.ids,
            elements=args.elements,
            sources=args.sources,
            final_job=args.final_job,
            check=args.check,
        )
    except (ValueError, OSError, TypeError, KeyError, IndexError, OverflowError) as e:
        cli.error(str(e))
    print(f"{n} rows")
