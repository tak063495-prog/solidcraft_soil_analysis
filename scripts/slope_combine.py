"""Rebuild one chronological slope section from several retained milestone series."""

import argparse
import tempfile
from contextlib import nullcontext
from pathlib import Path

from slope_csv import load, write_rows
from slope_points import PeakHistory
from slope_section import (
    Sections,
    read_failed,
    read_final,
    read_snapshot,
    require,
    summarize,
    validate_output,
    verified_job,
    write_view,
)


def plan(folders, through):
    require(folders, "no retained sections")
    info = view = None
    slots = {}
    for folder in folders:
        data = load(folder)
        if info is None:
            info, view = data["info"], data["view"]
        require(data["info"] == info and data["view"] == view, "different job or mesh")
        for frame in data["frames"]:
            gen = frame["summary"]["generation"]
            require(type(gen) is int and gen > 0, "invalid generation")
            if through is not None and gen > through:
                break
            require(gen not in slots, f"duplicate generation {gen}")
            slots[gen] = (folder, frame)
    require(through is None or through in slots, "missing requested generation")
    return info, view, sorted(slots.items())


def combine(
    mesh, folders, through=None, final_job=None, *, peaks=None, failed_job=None
):
    require(final_job is None or failed_job is None, "choose one terminal job")
    info, view, slots = plan(folders, through)
    sections = Sections(mesh)
    require(
        info["mesh_sha256"] == sections.mesh_digest and view == sections.view,
        "different mesh",
    )
    # Keep only the last state needed by each input series, never duplicate raw checkpoints.
    last = {folder: gen for gen, (folder, _) in slots}
    previous = {}
    for gen, (folder, expected) in slots:
        slot = folder / f"generation-{gen}"
        job = verified_job((slot / "job.json").read_bytes(), sections.mesh_digest)
        require(job["job_id"] == info["job_id"], "different job")
        rec, run = read_snapshot(slot, job)
        require(rec["generation"] == gen, "wrong retained generation")
        prior = previous.pop(folder, None)
        consecutive = prior is sections.previous
        sections.add(job, rec, run)
        if consecutive:
            original = sections.frames[-1]
        else:
            # Every input series starts at its seed. Recheck its own differences
            # separately from the changes across the merged sequence.
            original, _ = summarize(
                rec,
                run,
                job,
                sections.xyz,
                sections.corners,
                sections.volumes,
                sections.nodes,
                prior,
            )
        require(original == expected, "different reconstructed source frame")
        if peaks is not None:
            peaks.append(run, sections.previous)
        if gen != last[folder]:
            previous[folder] = sections.previous
        del run
    data = sections.data()
    require(data["info"] == info, "different source identity")
    if final_job is not None or failed_job is not None:
        rec, run = (
            read_final(final_job, sections.job)
            if final_job is not None
            else read_failed(failed_job, sections.job)
        )
        sections.add(sections.job, rec, run)
        if peaks is not None:
            peaks.append(run, sections.previous)
    return sections.data()


def export(
    mesh,
    folders,
    output,
    *,
    through=None,
    final_job=None,
    failed_job=None,
    check=False,
    peaks=False,
):
    if not check:
        validate_output(
            [*folders, *(p for p in (final_job, failed_job) if p is not None)], output
        )
    with tempfile.TemporaryFile() if peaks else nullcontext() as stream:
        history = PeakHistory(stream) if peaks else None
        data = combine(
            mesh, folders, through, final_job, failed_job=failed_job, peaks=history
        )
        if check:
            require(load(output) == data, "different combined section")
        else:
            write_view(output, data)
        if history is not None:
            write_rows(output / "peaks.csv", history.rows(data), check)
    return len(data["frames"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mesh", type=Path)
    cli.add_argument("output", type=Path, help="new view directory outside the inputs")
    cli.add_argument(
        "folders",
        type=Path,
        nargs="+",
        help="milestone directories recorded with --keep",
    )
    cli.add_argument(
        "--through", type=int, help="last generation to include (must exist)"
    )
    terminal = cli.add_mutually_exclusive_group()
    terminal.add_argument(
        "--failed-job",
        type=Path,
        help="append the last accepted equilibrium before a terminal rejection",
    )
    terminal.add_argument(
        "--final-job",
        type=Path,
        help="append the completed initial equilibrium from this job",
    )
    cli.add_argument("--check", action="store_true")
    cli.add_argument(
        "--peaks",
        action="store_true",
        help="also write or verify peaks.csv in the same pass",
    )
    args = cli.parse_args()
    try:
        n = export(
            args.mesh,
            args.folders,
            args.output,
            through=args.through,
            final_job=args.final_job,
            failed_job=args.failed_job,
            check=args.check,
            peaks=args.peaks,
        )
    except (ValueError, OSError, TypeError, KeyError, IndexError, OverflowError) as e:
        cli.error(str(e))
    if args.check:
        print(f"Verified {n} combined snapshots")
