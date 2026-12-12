"""Independently remeasure STEP, VTU cell volumes and stresses for the CAD examples."""

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import meshio
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from cad_layers import step_volume


def compare(job):
    meta = json.loads((job / "ground/bodies.json").read_bytes())
    volumes = {
        r["id"]: step_volume(job / "ground" / r["step"]) for r in meta["regions"]
    }
    with (job / "stage-bodies.csv").open(encoding="utf8", newline="") as stream:
        records = list(csv.DictReader(stream))
    frames = json.loads((job / "results/export-verification.json").read_bytes())[
        "frame_count"
    ]
    if len(records) != frames * len(volumes):
        raise ValueError("incomplete body table")
    expected = iter(records)
    initial = {}
    previous = {}
    for index in range(frames):
        grid = meshio.read(job / f"results/stage-{index:03}.vtu")
        (kind,) = grid.cells_dict
        ids = grid.cell_data_dict["original_element_id"][kind].ravel()
        group = grid.cell_data_dict["region_id"][kind].ravel()
        prefix = "volume_average_" if kind == "tetra10" else ""
        stress = grid.cell_data_dict[
            prefix + "effective_stress_compression_positive_kpa"
        ][kind][:, 2]
        xyz = grid.points[grid.cells_dict[kind][:, :4]]
        basis = xyz[:, 1:] - xyz[:, :1]
        weights = np.linalg.det(basis) / 6
        if (
            np.any(weights <= 0)
            or len(set(ids)) != len(ids)
            or not set(group) <= set(volumes)
        ):
            raise ValueError("invalid VTU element set")
        if index == 0:
            # All soil bodies are initially active in these particular examples.
            initial = dict(zip(ids, weights, strict=True))
        for key, step in volumes.items():
            row = next(expected)
            mask = group == key
            present = set(ids[mask])
            prior = previous.get(key, present)
            if index == 0 and not math.isclose(
                np.sum(weights[mask]), step, rel_tol=1e-12
            ):
                raise ValueError("box mesh volume differs from STEP")
            stress_zz = (
                np.average(stress[mask], weights=weights[mask]) if present else None
            )
            reference = {
                "frame_index": index,
                "region_id": key,
                "cad_volume_m3": step,
                "mesh_volume_m3": step,
                "active_cells": len(present),
                "active_volume_m3": np.sum(weights[mask]),
                "deactivated_volume_m3": math.fsum(initial[i] for i in prior - present),
                "activated_volume_m3": math.fsum(initial[i] for i in present - prior),
                "mean_effective_zz_kpa": stress_zz,
            }
            if row.keys() != reference.keys():
                raise ValueError("unknown report columns")
            for label, value in reference.items():
                if value is None:
                    if row[label] != "":
                        raise ValueError("inactive stress")
                elif not math.isclose(
                    value, float(row[label]), rel_tol=1e-12, abs_tol=1e-12
                ):
                    raise ValueError((index, key, label, value, row[label]))
            previous[key] = present
    print(
        job.name,
        frames,
        len(records),
        "rows",
        len(records) * len(records[0]),
        "fields matched",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("jobs", nargs="+", type=Path)
    for job in cli.parse_args().jobs:
        compare(job)
