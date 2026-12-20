"""Check a pinned force archive without compiling the integration kernel."""

import argparse
import gzip
import hashlib
import sys
from pathlib import Path

import numpy as np
from solve import solve

# isort: split
from dual import norms, orient
from history import c, db, integrate, records, require, verified

# isort: split
from paired_inverse import enclosure

# isort: split
from products import certified_weights

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent.parent), str(HERE.parent / "2026-12-16-accuracy")]
from endpoint import FIELDS, extended_kernel
from patch_dump import PINS

from scripts import trial_corrections as tc


def check(folder, step=881, only=None):
    require(step in (881, 882, 883))
    home = HERE.parent / f"2026-12-20-rc{step-870}"
    file, digest = db.FIXED_FILES[step]
    count = step - 857
    require(tc.audit(digest, end=step) == 1200 * count)
    result = c.load(file)
    require(
        c.digest(file) == digest
        and result["step"] == step
        and result["prior"] == db.fixed_prefix(step)
        and result["executor"] == extended_kernel.EXECUTOR
    )
    incoming = verified(c.load(records(step)[0]), step)
    raw = gzip.decompress((home / f"fields{step}.bin.gz").read_bytes())
    fields = np.frombuffer(raw[750:], "<f8").reshape(2, 2, count, 750)
    free = np.isnan(c.geometry().constraint)
    require(free.tobytes() == raw[:750])
    for i, side in enumerate(("plus", "minus")):
        if only and only != side:
            continue
        for depth in (9, 14):
            require(
                c.digest(folder / f"ep{step}{side}.depth-{depth}.json")
                == PINS[step, side, depth]
            )
        row = result["sides"][side]
        shift = c.load(home / f"shift-{side}.json")
        field = fields[i, 1, -1]
        require(
            np.array_equal(field[free], shift["field"])
            and np.array_equal(field[~free], fields[i, 0, -1, ~free])
        )
        require(
            c.load(folder / f"accepted{side}.json") == {**shift, "row": row}
            and shift["side"] == side
            and shift["source_hash"] == FIELDS[step, side]
            and shift["sha256"]
            == result["input_sha256"][side]
            == hashlib.sha256(field.tobytes()).hexdigest()
            and shift["roundoff_m"] == result["roundoff_m"][side] < 1e-18
            and row["transport"] == incoming[side]
            and row["incoming"] == incoming[side]["incoming"]
            and 0 < row["shift_upper"]
            and 0 < sum(row["shift_force"])
            and row["after"]["history_upper"]
            <= row["after"]["combined_history_shift_upper"]
            and row["after"]["upper"] < 10**8
            and 0 < row["corrected_error_upper"] <= 10**9 - row["change_upper"]
        )
        item = integrate(folder, step, side)
        require(item == incoming[side]["feedback"] and item["centered"])
        if step == 881:
            old = integrate(folder, step, side, baseline=True)
            require(
                old == c.load(folder / f"base881{side}.json")
                and item["history_upper"]
                < old["history_upper"]
                == {"plus": 89704633, "minus": 89709440}[side]
            )
        audit = row["load_bounds"]
        path = folder / f"term{step}{side}.json"
        require(c.digest(path) == audit["terminal_sha256"])
        term = c.load(path)
        require(
            term["side"] == side
            and term["record"] == row["record"]
            and term["step"] == step
            and term["prior"] == result["prior"]
        )
        C = orient(np.asarray(term["center"], object))
        E = np.asarray(term["radius"], object)
        rate, box = enclosure(C, E, np.asarray(audit["signed_load"], object) + 1)
        require(
            audit["signs"] == 2
            and box.tolist() == audit["signed_box"]
            and rate
            == row["factor_ppb"]
            < audit["direct_ppb"]
            == certified_weights(norms(C) + E)[0]
        )
        if step >= 882:
            # Rebuild the signed defect and force enclosure from displacements
            # and archived patch integrals, independent of the saved field.
            rebuilt = solve(folder, folder, folder, side, step)
            require(rebuilt == {**shift, "row": row})
        print(side, row["after"]["upper"], rate, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("--step", type=int, choices=(881, 882, 883), default=881)
    p.add_argument("--only", choices=("plus", "minus"))
    check(**vars(p.parse_args()))
