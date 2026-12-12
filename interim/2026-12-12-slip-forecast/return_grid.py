"""Compare C-01 return reversals on complete trial grids and identical coordinates."""

import argparse
import json
from pathlib import Path

import numpy as np
from return_path import HERE, LEVELS, P21, STATUS, sha, states

FIELDS = ("plastic_slip", "accumulated")
PRIOR = P21 / "c01/original/return-point-differences.npz"


def retain(work, path):
    endpoints = []
    histories = []
    hashes = []
    for n in LEVELS:
        folder = work / f"original-{n}"
        record = json.loads((HERE / f"return-{n}.json").read_bytes())
        assert record["level"] == n and record["source_sha256"] == sha(PRIOR)
        for name, h in record["files_sha256"].items():
            assert sha(folder / name) == h
        hashes.append(record["files_sha256"]["samples.jsonl"])
        end, points = states(folder, 6)
        assert len(end) == record["accepted_return"] and len(points) == 1 + 2 * len(end)
        endpoints.append(end)
        histories.append(points)
    trials = set.intersection(*endpoints)
    times = sorted(set.intersection(*(set(h) for h in histories)))
    assert trials <= set(times) and times[0] == 0 and times[-1] == 1
    assert set(np.arange(1, 257) / 256) <= trials
    values = [[h[t] for t in times] for h in histories]

    def field(i):
        return np.asarray(
            [
                [[r[i] if i else STATUS.index(r[i]) for r in row] for row in h]
                for h in values
            ]
        )

    with path.open("xb") as out:
        np.savez_compressed(
            out,
            progress=times,
            common_trial_end=[t in trials for t in times],
            sample_sha256=hashes,
            contact_status=field(0).astype(np.uint8),
            plastic_slip_native_m=field(1),
            accumulated_native_m=field(2),
        )


def dots(native):
    if native.ndim == 3:
        native = native[:, :, :, None]
    if (
        native.ndim != 4
        or native.shape[0] != 3
        or native.shape[-1] not in (1, 3)
        or not np.isfinite(native).all()
    ):
        raise ValueError("expected finite histories at three levels")
    a, b = -np.diff(native, axis=0)
    return (a * b).sum(-1)


def cohort(t, d):
    assert len(t) == len(d) and t[0] == 0 and t[-1] == 1 and (np.diff(t) > 0).all()
    negative = d < 0
    initial = negative[0]
    first = {}
    for p in np.flatnonzero(~initial & negative.any(axis=0)):
        i = np.flatnonzero(negative[:, p])[0]
        first[str(p)] = {
            "left": float(t[i - 1]),
            "right": float(t[i]),
            "before_m2": float(d[i - 1, p]),
            "after_m2": float(d[i, p]),
        }
    return {
        "endpoints": len(t) - 1,
        "entry_points": np.flatnonzero(initial).tolist(),
        "first_new": first,
        "negative_counts": [int(negative[1:, m].sum()) for m in [initial, ~initial]],
    }


def report(path):
    results = {}
    with (
        np.load(path, allow_pickle=False) as new,
        np.load(PRIOR, allow_pickle=False) as old,
    ):
        for n, h in zip(LEVELS, new["sample_sha256"], strict=True):
            assert (
                h
                == json.loads((HERE / f"return-{n}.json").read_bytes())["files_sha256"][
                    "samples.jsonl"
                ]
            )
        for record in (old, new):
            t = record["progress"]
            assert t[0] == 0 and t[-1] == 1 and (np.diff(t) > 0).all()
            assert (
                record["common_trial_end"].dtype == np.bool_
                and record["common_trial_end"].shape == t.shape
            )
            label = record["contact_status"]
            assert label.shape == (3, len(t), 32) and np.isin(label, [0, 1, 2]).all()
        canonical = np.arange(1, 257) / 256
        ix, iy = [
            np.searchsorted(record["progress"], canonical) for record in (old, new)
        ]
        np.testing.assert_array_equal(old["progress"][ix], canonical)
        np.testing.assert_array_equal(new["progress"][iy], canonical)
        for index, n in enumerate(LEVELS):
            entry = json.loads((HERE / f"return-{n}.json").read_bytes())
            for key, diff in entry["common_grid_differences"].items():
                change = new[key][index, iy] - old[key][index, ix]
                assert (
                    np.count_nonzero(change)
                    if key == "contact_status"
                    else abs(change).max()
                ) == diff
            for item in entry["window"]:
                idx = np.searchsorted(new["progress"], item["t"])
                if idx < len(new["progress"]) and new["progress"][idx] == item["t"]:
                    np.testing.assert_array_equal(
                        new["plastic_slip_native_m"][index, idx, 10], item["slip_m"]
                    )
                    assert (
                        new["accumulated_native_m"][index, idx, 10]
                        == item["accumulated_m"]
                    )
        for field in FIELDS:
            arrays = [r[field + "_native_m"] for r in (old, new)]
            a, b = map(dots, arrays)
            np.testing.assert_array_equal(a, old[field + "_dot_m2"])
            for label in ("trial", "including_mid"):
                masks = [
                    (r["common_trial_end"] | (r["progress"] == 0))
                    if label == "trial"
                    else np.ones_like(r["progress"], dtype=bool)
                    for r in (old, new)
                ]
                x, y = [
                    r["progress"][m] for r, m in zip((old, new), masks, strict=True)
                ]
                t, i, j = np.intersect1d(x, y, assume_unique=True, return_indices=True)
                left, right = a[masks[0]], b[masks[1]]
                original = cohort(x, left)
                observed = cohort(y, right)
                before = left[i]
                after = right[j]
                assert set(np.arange(257) / 256) <= set(t)
                results[field + "/" + label] = {
                    "original": original,
                    "observed": observed,
                    "matched_positive_progress_count": len(t) - 1,
                    "negative_to_nonnegative": int(
                        ((before[1:] < 0) & (after[1:] >= 0)).sum()
                    ),
                    "nonnegative_to_negative": int(
                        ((before[1:] >= 0) & (after[1:] < 0)).sum()
                    ),
                    "maximum_absolute_dot_change_m2": float(
                        np.max(abs(before - after))
                    ),
                    "status_mismatch_count": int(
                        np.count_nonzero(
                            old["contact_status"][:, masks[0]][:, i]
                            != new["contact_status"][:, masks[1]][:, j]
                        )
                    ),
                }
    return {"prior_sha256": sha(PRIOR), "replay_sha256": sha(path), "records": results}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("folder", type=Path)
    args = cli.parse_args()
    path = args.folder / "return-grid.npz"
    retain(args.work, path)
    with (args.folder / "return-grid.json").open("x", newline="\n") as f:
        print(json.dumps(report(path), indent=2, allow_nan=False), file=f)
