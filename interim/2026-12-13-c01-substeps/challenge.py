"""Require rejection of nine single-field edits on a real geostatic sample."""

import argparse
from pathlib import Path
from assess import GRID, History
from balance import reassemble
from uniform import path_case, read, require


class Sample:
    count = 1
    n = GRID

    def __init__(self, history, column=None):
        self.history = history
        self.folder = history.folder
        self.column = column

    def grid(self, key, n):
        sample = self.history.grid(key, n)[:1].copy()
        if key == self.column:
            sample.flat[0] += 0.05
        return sample


def challenge(work):
    case = path_case("alternate", 1024)
    folder = work / "alternate1024"
    require(case == read(folder / "input.json"), "wrong case")
    h = History(
        folder / "fields", "native", GRID, read(folder / "result.json")["stages"]
    )
    require(h.count == 7 * GRID, "need the complete alternate history")
    reassemble(Sample(h), case)
    for key, reason in (
        ("u", "boundary_m"),
        ("stress", "force_residual_ratio"),
        ("traction", "force_residual_ratio"),
        ("reaction", "reaction_component_kn"),
        ("jump", "jump_m"),
        ("plastic_slip", "slip_length_excess_m"),
        ("physical_pressure", "contact_pressure_kpa"),
        ("water_load", "water_load_kn"),
        ("endpoint_work", "work_kpa_m"),
    ):
        try:
            reassemble(Sample(h, key), case)
        except ValueError as error:
            require(
                str(error).startswith(reason + " failed:"), "unrelated audit failure"
            )
            print(key, reason)
        else:
            raise ValueError("mutation not detected: " + key)


if __name__ == "__main__":
    require(__debug__, "enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    challenge(cli.parse_args().work)
