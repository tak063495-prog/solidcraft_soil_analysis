"""Assemble physical residuals and independently bound normal integration error."""

import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = HERE.parent / "2026-12-16-refinement"
sys.path.insert(0, str(R))

import pressure_check
from contact import WINDOWS, c, exact, require, trace, yield_ratio
from correct import digest, readmodel

# Hash the numeric arrays in row-major little-endian form, not ZIP metadata.
D8 = {
    "plus": "a1ee915b75af35ad986292f0fcf36910c386eb85cc060facad4b0c7664050dbd",
    "minus": "34ffa5847cc9b36cf6e37aef7e87389b0c52a8169112ec86f7bba3d3f64573b4",
}
ANCHOR = {
    "plus": "365c631df95961ea29ed28e621cd70be193e01e13d51868a7ae72a5bfa2ab890",
    "minus": "878283be38acf1d7e5f040e92ba8d852e01fa290e0b2437a1006b4d608a0bc67",
}

FIRST = 858
LAST = 4156


def assemble(root, side, model, checks):
    """Load the actual inputs of the independent pass, never its Newton updates."""
    require(digest(model["fields"]) == D8[side], "different d8 path")
    z = model["z"].copy()
    with np.load(root / (side + "857.npz")) as anchor:
        require(
            str(anchor["side"]) == side and tuple(anchor["range"]) == (830, 857),
            "wrong anchor",
        )
        require(digest(anchor["fields"]) == ANCHOR[side], "changed prior correction")
        z[829:857] = anchor["z"]
        np.testing.assert_array_equal(
            z[829:857], trace(anchor["fields"], model["ids"], model["other"])
        )
    mask = np.zeros(LAST, bool)
    for a, b in WINDOWS.values():
        mask[a - 1 : b] = True
    q = np.zeros_like(z)
    errors = np.zeros_like(z[:, :, :2])
    info = np.zeros((2, LAST, 5))
    provenance = []
    for name in checks:
        with np.load(root / (name + ".npz")) as d:
            a, b = map(int, d["range"])
            sl = slice(a - 1, b)
            require(
                str(d["side"]) == side
                and (a, b) in [(830, 1049), (2003, 3613), (3706, LAST)],
                "invalid interval",
            )
            require(not np.any(mask[sl]), "overlap")
            if a == 830:
                np.testing.assert_array_equal(d["base"][:28], z[829:857])
            z[sl] = d["base"]
            require(
                digest(z[a - 2 : b]) == str(d["history_hash"]), "different input path"
            )
            mask[sl] = True
            q[sl, :, :2] = d["f"]
            errors[sl] = d["e"]
            info[:, sl] = d["meta"]
            require(
                np.all(info[:, sl, 2] > 0) and not info[:, sl, 3].any(),
                "incomplete surface",
            )
            opt = json.loads(str(d["options"]))
            require(
                opt["side"] == side and opt["part"] != "c", "split replay not permitted"
            )
            opt.setdefault("memory", 0)
            provenance.append(
                {
                    "start": a,
                    "stop": b,
                    "history": digest(z[a - 2 : b]),
                    "rule": {
                        k: opt[k]
                        for k in (
                            "tol",
                            "rotation",
                            "guard",
                            "depth",
                            "start",
                            "interpolation",
                            "memory",
                        )
                    },
                }
            )
    require(
        mask.all()
        and np.isfinite(z).all()
        and np.isfinite(q).all()
        and np.isfinite(errors).all()
        and np.isfinite(info).all(),
        "missing data",
    )
    return z, q, errors, info, provenance


def verify(root, side, checks):
    model = readmodel(root, side)
    g = c.geometry()
    free = model["free"]
    ix = model["ix"]
    ids, other = model["ids"], model["other"]
    np.testing.assert_array_equal(free, np.isnan(g.constraint))
    z, q, e, info, provenance = assemble(root, side, model, checks)
    u = model["fields"].copy()
    opened = np.zeros(LAST, bool)
    for label, (a, b) in WINDOWS.items():
        if label != "stick":
            opened[a - 1 : b] = True
    path = slice(FIRST - 1, LAST)
    for i in range(FIRST - 1, LAST):
        if not opened[i]:
            u[i, free] = model["origin"][i] + model["lift"] @ (
                z[i].ravel() - model["offset"][i]
            )
    np.testing.assert_array_equal(u[path, ~free], model["fields"][path, ~free])
    actual = trace(u[path], ids, other)
    delta = abs(actual - z[path]).max(axis=(1, 2))
    require(delta.max() < 1e-15, "bad transfer")
    gap = []
    for i in range(FIRST - 1, LAST):
        if opened[i]:
            nodes = u[i].reshape(-1, 3)
            kind = pressure_check.normal(nodes[ids, 2], nodes[other, 2], ix)[0]
            require(kind == "open", "invalid friction reset")
        else:
            q[i, :, 2] = exact(actual[i - FIRST + 1, :, 2], ix, 10)[0]
        bulk = (g.k @ u[i] + g.initial - model["load"][i]).reshape(-1, 3)
        bulk[ids] += q[i]
        bulk[other] -= q[i]
        scale = max(1.0, np.linalg.norm(model["load"][i]))
        ratio = np.linalg.norm(bulk.ravel()[free]) / scale
        law = yield_ratio(g, u[i])
        diff = np.sqrt(2.0) * np.linalg.norm(e[i]) / scale
        gap.append([ratio, law, diff, np.max(abs(u[i] - model["fields"][i]))])
    metrics = np.array(gap)
    print(
        side,
        "maximum",
        metrics.max(axis=0),
        "at",
        metrics.argmax(axis=0) + FIRST,
        "above threshold",
        np.sum(metrics[:, 0] >= 1e-10),
        flush=True,
    )
    require(
        np.isfinite(metrics).all()
        and metrics[:, 0].max() < 1.0e-10
        and metrics[:, 1].max() <= 1.0e-8,
        "invalid residual or yield",
    )
    details = []
    normal = pressure_check.forces(
        u[path],
        ids,
        other,
        ix,
        root / "normal.exe",
        q[path, :, 2],
        metrics[:, 0],
        model["load"][path],
        first=FIRST,
        details=details,
        target_atto=25_000_000,
    )
    require(normal["below"] == len(metrics), "unresolved normal integration")
    upper = np.array([r[3] for r in details]) * 1e-18
    require(np.all(upper + metrics[:, 2] < 1e-10), "check second rule")
    extrema = {}
    for name, v in (
        ("relative", metrics[:, 0]),
        ("rule_difference", metrics[:, 2]),
        ("with_normal_and_difference", upper + metrics[:, 2]),
        ("yield", metrics[:, 1]),
        ("vs_d8_m", metrics[:, 3]),
        ("transfer_m", delta),
    ):
        extrema[name] = {"max": float(v.max()), "step": int(v.argmax()) + FIRST}
    title = root / ("surface-" + side)
    data = {
        "direction": side,
        "d8_fields": D8[side],
        "prior_fields": ANCHOR[side],
        "start": FIRST,
        "end": LAST,
        "checked": len(metrics),
        "fully_open": int(opened.sum()),
        "active": int((~opened[path]).sum()),
        "max_depth": int(info[:, path, 1].max()),
        "exhausted": int(info[:, path, 3].sum()),
        "extrema": extrema,
        "normal": normal,
        "partial_refinement_target_atto": 25_000_000,
        "segments": provenance,
    }
    with title.with_suffix(".csv").open("x", encoding="utf8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "step",
                "open",
                "relative",
                "yield",
                "rule_difference",
                "vs_d8_m",
                "with_normal",
                "upper_normal_plus_rule_difference",
                "depth",
                "leaves",
                "trace_error_m",
            ]
        )
        for i, row in enumerate(metrics):
            j = i + FIRST - 1
            w.writerow(
                [
                    j + 1,
                    int(opened[j]),
                    *row,
                    upper[i],
                    upper[i] + row[2],
                    int(info[:, j, 1].max()),
                    int(info[:, j, 2].sum()),
                    delta[i],
                ]
            )
    np.savez_compressed(
        title,
        u=u[path],
        traction=q[path],
        jump=z,
        metrics=metrics,
        meta=info[:, path],
        difference=e[path],
        normal_details=np.array(details, dtype=np.int64),
        ids=ids,
        other=other,
        ix=ix,
    )
    with title.with_suffix(".json").open("x", encoding="utf8", newline="\n") as f:
        json.dump(data, f, ensure_ascii=False, allow_nan=False, indent=2)
        f.write("\n")
    print(side, extrema, normal, flush=True)


if __name__ == "__main__":
    verify(Path(sys.argv[1]), sys.argv[2], sys.argv[3:])
