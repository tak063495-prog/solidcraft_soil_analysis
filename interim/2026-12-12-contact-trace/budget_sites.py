"""Export or check the active C-02 slip sites and replay the original P4 polynomials."""

import argparse
import hashlib
import io
import math
from pathlib import Path

import numpy as np
from budget_rule import read_tree, verify_budget
from budget_tree import BATCH, load_paths, parts
from slip_area import CASES, RATIO, chain

ALPHA = np.asarray(chain.face.base.prev.ALPHA)
A, B, C = np.eye(3)
AB, BC, CA = (A + B) / 2, (B + C) / 2, (C + A) / 2
SUB = np.array([(A, AB, CA), (AB, B, BC), (CA, BC, C), (AB, BC, CA)])
NAMES = {case.split("-")[0]: case for case in CASES}
HEADER = "face,leaf,depth,site,bary0,bary1,bary2,x_m,y_m,area_weight_m2"
EXTRA = ",side,step,inside_continuous_prefix,slip_x_m,slip_y_m"


def batches(codes, empty, data):
    """Use affine maps only. The P4 Bernstein subdivision is not needed."""
    codes = codes[~empty]
    faces, levels = parts(codes)
    for face in (0, 1):
        where = np.flatnonzero(faces == face)
        for start in range(0, len(where), BATCH):
            idx = where[start : start + BATCH]
            d = levels[idx]
            v = np.broadcast_to(np.eye(3), (len(idx), 3, 3)).copy()
            for k in range(1, int(d.max()) + 1):
                sel = d >= k
                digit = (codes[idx[sel]] >> (2 * (d[sel] - k))) & 3
                v[sel] = SUB[digit] @ v[sel]
            bary = (np.asarray(data["barycentric"]) @ v).reshape(-1, 3)
            xy = bary @ np.array([[0.0, 0.0], [face, 1 - face], [1.0, 1.0]])
            w = np.outer(0.5 / 4.0**d, data["weights"]).ravel()
            assert np.min(bary) > 0 and np.min(w) > 0
            assert np.max(abs(bary.sum(axis=1) - 1)) < 2e-15
            yield face, codes[idx], d, bary, xy, w


def nodal(bary):
    """Direct Lagrange interpolation on the full parent face."""
    trace = np.ones((len(bary), 15))
    for k in range(4):
        for axis, powers in enumerate(ALPHA.T):
            sel = powers > k
            if sel.any():
                trace[:, sel] *= (4 * bary[:, axis, None] - k) / (k + 1)
    assert np.max(abs(trace.sum(axis=1) - 1)) < 1e-14
    return trace


def slips(trace, jumps):
    # The nominal projection is evaluated independently of the enclosure update.
    value = np.zeros((len(trace), 2))
    for u in jumps:
        jump = trace @ u
        radius = -RATIO * jump[:, 2]
        assert np.all(radius > 0)
        trial = jump[:, :2] - value
        length = np.hypot(*trial.T)
        mobile = length > radius
        value[mobile] = (
            jump[mobile, :2]
            - trial[mobile] * (radius[mobile] / length[mobile])[:, None]
        )
        yield value


def validate(data, sums, case, last):
    rows = data["series"][case]["rows"][: last + 1]
    expected = np.array([r["six_m3"] for r in rows])
    delta = np.linalg.norm(sums - expected, axis=1)
    assert np.all(delta <= 1e-18), (case, delta.max())
    return float(delta.max())


def verify_all(stop=None):
    data = verify_budget()
    paths = load_paths()
    sums = [np.zeros((len(jumps), 2)) for jumps, _, _ in paths]
    for face, _, _, bary, _, w in batches(*read_tree(), data):
        if stop and stop.exists():
            raise RuntimeError("stop requested")
        trace = nodal(bary)
        for total, (jumps, _, _) in zip(sums, paths, strict=True):
            for i, value in enumerate(slips(trace, jumps[:, face])):
                total[i] += w @ value
    return {
        case: validate(data, total, case, len(total) - 1)
        for case, total in zip(CASES, sums, strict=True)
    }


def transfer(stream, check, data, leaves, selection=None, stop=None):
    digest = hashlib.sha256()

    def emit(raw):
        if check:
            if stream.read(len(raw)) != raw:
                raise ValueError("different CSV content")
        else:
            stream.write(raw)
        digest.update(raw)

    emit((HEADER + (EXTRA if selection else "") + "\n").encode("ascii"))
    count = 0
    weights = []
    if selection:
        case, last, jumps = selection
        row = data["series"][case]["rows"][last]
        tag = f",{case.split('-')[0]},{row['step']},{int(row['inside_continuous_prefix'])}"
        sums = np.zeros((last + 1, 2))
    for face, codes, d, bary, xy, w in batches(*leaves, data):
        if stop and stop.exists():
            raise RuntimeError("stop requested")
        weights.append(math.fsum(w))
        count += len(w)
        if selection:
            for i, field in enumerate(slips(nodal(bary), jumps[: last + 1, face])):
                sums[i] += w @ field
        buf = io.StringIO()
        points = np.column_stack([bary, xy, w]).tolist()
        for i, pt in enumerate(points):
            line = f"{face},{codes[i // 6]},{d[i // 6]},{i % 6}," + ",".join(
                map(repr, pt)
            )
            if selection:
                line += f"{tag},{float(field[i, 0])!r},{float(field[i, 1])!r}"
            buf.write(line + "\n")
        emit(buf.getvalue().encode("ascii"))
    if check and stream.read(1):
        raise ValueError("unexpected extra rows")
    area = math.fsum(weights)
    assert count == data["mesh"]["points"]
    assert abs(area + data["mesh"]["skipped_m2"] - 1) < 1e-15
    report = {"points": count, "area_m2": area, "sha256": digest.hexdigest()}
    if selection:
        report["maximum_integral_difference_m3"] = validate(data, sums, case, last)
    return report


def write_csv(output, check=False, side=None, step=None):
    if output.suffix.lower() != ".csv":
        raise ValueError("expected a CSV path")
    data = verify_budget()
    leaves = read_tree()
    selection = None
    if side is not None or step is not None:
        if side not in NAMES or step is None:
            raise ValueError("specify both side and step")
        case = NAMES[side]
        rows = data["series"][case]["rows"]
        last = [r["step"] for r in rows].index(step)
        selection = case, last, load_paths()[list(CASES).index(case)][0]
    with output.open("rb" if check else "xb") as stream:
        try:
            return transfer(
                stream, check, data, leaves, selection, output.with_suffix(".stop")
            )
        except BaseException:
            if not check:
                stream.close()
                output.unlink()
            raise


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", nargs="?", type=Path)
    cli.add_argument("--side", choices=NAMES)
    cli.add_argument("--step", type=int)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--verify-all", action="store_true")
    args = cli.parse_args()
    if args.verify_all:
        if args.output or args.check or args.side or args.step is not None:
            cli.error("use --verify-all alone")
        print(verify_all(Path("budget-sites.stop")))
    elif args.output:
        print(write_csv(args.output, args.check, args.side, args.step))
    else:
        cli.error("provide a CSV file name or --verify-all")
