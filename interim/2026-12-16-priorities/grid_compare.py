"""Compare NC-01 meshes in physical coordinates, keeping the contact split."""

import json
import sys
from pathlib import Path

import numpy as np
from cell_grid import build, cell_audit, ref, surface

audit, close, paired, read = (
    cell_audit.audit,
    cell_audit.close,
    cell_audit.paired,
    cell_audit.read,
)

CASES = ("regular-3", "inward-3", "outward-3", "inward-2", "outward-2")


def evaluate(coarse, v, fine, *, nested=False):
    values = np.full((len(fine["nodes"]), v.shape[1]), np.nan)
    points = np.asarray(fine["nodes"])
    nodes = np.asarray(coarse["nodes"])
    live = ref.cells(fine)
    for b in (1, 2):
        target = live[np.asarray(fine["region_ids"]) == b]
        ids = np.unique(target)
        captured = np.zeros(len(target), bool)
        for t in ref.cells(coarse)[np.asarray(coarse["region_ids"]) == b]:
            xyz = nodes[t]
            r = (points[ids] - xyz[0]) @ np.linalg.inv(xyz[1:4] - xyz[0])
            within = (r.min(axis=1) >= -1e-12) & (r.sum(axis=1) <= 1 + 1e-12)
            q = ids[within]
            if not len(q):
                continue
            weights = ref.basis(r[within])[0]
            close(weights @ xyz, points[q], 1e-13)
            pred = weights @ v[t]
            seen = np.isfinite(values[q, 0])
            close(pred[seen], values[q][seen], 1e-13)
            values[q] = pred
            if nested:
                mask = np.zeros(len(points), bool)
                mask[q] = True
                all_inside = mask[target].all(axis=1)
                assert not np.any(captured & all_inside)
                captured |= all_inside
        if nested:
            assert captured.all()
    assert np.isfinite(values).all()
    return values


def transfer(fine, coarse, v):
    return evaluate(coarse, v, fine, nested=True)


def compare(root, key):
    old, new = [root / (key + "-" + str(i)) for i in (1, 2)]
    gaps = paired(old, new, transfer=transfer)
    return gaps


def verify(root, key, exe):
    layout, h = key.split("-")
    traces = []
    results = []
    for level in (1, 2):
        expected = build(layout, level, int(h) / 16)
        job = root / (key + "-" + str(level))
        row = audit(job, (level, 3, 8, True, 1, int(h) / 16), exe, expected=expected)
        traces.append(surface.surface(expected[0], read(job / "result.json"), row))
        results.append(row)
    return {
        "runs": results,
        "surface": surface.compare(*traces),
        "volume": compare(root, key),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    root = Path(sys.argv[1])
    key = sys.argv[2]
    if len(sys.argv) == 3:
        rows = compare(root, key)
    else:
        record = verify(root, key, Path(sys.argv[3]))
        (root / (key + ".json")).write_text(
            json.dumps(record, indent=2, allow_nan=False) + "\n",
            encoding="utf8",
            newline="\n",
        )
        rows = record["volume"]
    print(
        key,
        [
            (round(q["relative_l2"] * 100, 4), round(q["max_gap_mm"], 5), q["node"])
            for q in rows
        ],
    )
