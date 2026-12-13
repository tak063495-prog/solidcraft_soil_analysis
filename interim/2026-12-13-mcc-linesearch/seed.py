"""Build only the isolated initial-guess experiment, preserving the Newton budget."""

import argparse
from pathlib import Path

from build import build

ORIGINAL = """        if !accepted {
            return Err(Error::Material("midpoint local line search failed".into()));
        }"""
NEW = """        if !accepted {
            if iteration == 0 && correction[7] < 0. {
                // One alternative seed, still within the original iteration budget.
                // No candidate from a rejected line search is used as state.
                x.fill(0.);
                for i in 0..6 {
                    x[i] = old.stress[i].v / scale;
                }
                continue;
            }
            return Err(Error::Material("midpoint local line search failed".into()));
        }"""


def change(crate):
    path = crate / "src/mcc_midpoint.rs"
    text = path.read_text(encoding="utf8")
    if text.count(ORIGINAL) != 1 or text.count("for _ in 0..40 {") != 1:
        raise ValueError("unexpected midpoint implementation")
    path.write_text(
        text.replace(ORIGINAL, NEW).replace(
            "for _ in 0..40 {", "for iteration in 0..40 {"
        ),
        encoding="utf8",
        newline="\n",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    build(p.parse_args().directory.resolve(), experiment=change)
