"""Compare additional depth coordinates without changing the pressure cell loads."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "2026-12-16-priorities"
sys.path.insert(0, str(PRIOR))
from cell_grid import build, cell_audit, run_case, surface

__all__ = ["HERE", "LEVELS", "PRIOR", "build", "cell_audit", "model", "surface"]

# Heights in 1/32 m. Contact at z = 16/32 m.
LEVELS = {
    "z4-10": (4, 10),
    "z3-10": (3, 10),
    "z2-10": (2, 10),
    "z3-8": (3, 8),
    "z3-12": (3, 12),
    "z2-8": (2, 8),
    "z5-11": (5, 11),
    "z2-6-11": (2, 6, 11),
    "z3-7-12": (3, 7, 12),
}


def model(key, level):
    marks = LEVELS[key]
    bottom = (0, *(j / 32 for j in marks), 0.5)
    upper = (
        (0.5, 0.625, 0.8125, 1.0) if len(marks) == 2 else (0.5, 0.625, 0.75, 0.875, 1.0)
    )
    return build("inward", level, bottom[1], layer_grid=(bottom, upper))


if __name__ == "__main__":
    exe, root = map(Path, sys.argv[1:3])
    for name in sys.argv[3:]:
        key, level = name.split("_")
        run_case(exe, root, name, model(key, int(level)))
