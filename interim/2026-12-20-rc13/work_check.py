"""Compare projected internal work on two fixed directions over both histories."""

import argparse
import hashlib
import json
import subprocess

from probe_work import HERE, F, Path, Solver, measure, np

# isort: split
from arc import read, require

KEYS = ("baseA", "deep")
SCALES = (0.1, 1.0, 10.0, -1.0)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_vectors(work, m):
    fields = []
    info = {}
    for name in KEYS:
        path = work / f"probe-{name}-0.npz"
        with np.load(path, allow_pickle=False) as z:
            v = z["v"]
        require(v.shape == m.load.shape and np.isfinite(v).all(), "bad direction")
        lengths = np.linalg.norm(m.full(v), axis=1)
        site = int(lengths.argmax())
        require(
            abs(lengths[site] - 1.0e-8) < 1.0e-20 and abs(m.load @ v) < 1.0e-17,
            "wrong scaling or work",
        )
        fields.append(v)
        info[name] = {
            "sha256": digest(path),
            "peak": site,
            "xy": m.coords[site].tolist(),
            "body": float(m.load @ v),
        }
    return fields, info


def replay(m, file, exe, vectors, dynamic):
    with np.load(file) as z:
        hist = z["u"]
        data = np.zeros((len(hist), 1 + 2 * len(m.free)))
        data[:, 0] = z["progress"][:, 0]
        data[:, 1 : 1 + len(m.free)][:, m.free] = hist
        data[:, 1 + len(m.free) :][:, m.free] = dynamic
        pieces = [
            [len(m.coords), len(m.cells), len(hist), F],
            m.coords,
            m.cells,
            *[m.full(v) for v in vectors],
            data,
            z["stress"],
        ]
        buf = b"".join(np.asarray(a, dtype="<f8").tobytes() for a in pieces)
    p = subprocess.run(
        [exe, "--ordered", "--work"], input=buf, stdout=subprocess.PIPE, check=True
    )
    count, load, peak, reaction, error, *values = map(float, p.stdout.split())
    require(
        count == len(hist)
        and load == data[-1, 0]
        and 0 <= peak < 1.0e-9
        and max(values[: len(hist)]) == peak
        and 0 <= reaction < 1e-6
        and 0 <= error < 1.0e-8,
        "failed Rust replay",
    )
    return np.asarray(values[len(hist) :]).reshape(len(hist), 3, 4), {
        "increments": int(count),
        "progress": load,
        "relative_free_residual": peak,
        "reaction_error_kn": reaction,
        "stress_error_kpa": error,
    }


def check(work, exe, key):
    m = Solver()
    vectors, info = load_vectors(work, m)
    file = work / f"{key}.npz"
    orig = json.loads((HERE.parent / "2026-12-20-rc10/turning.json").read_bytes())
    require(digest(file) == orig["sha256"][key], "different source")
    q, h, f = read(m, file)
    require(f == F and q[0] == 0 and np.all(np.diff(q) > 0), "wrong path")
    path = work / f"sample-{key}.npz"
    with np.load(path, allow_pickle=False) as z:
        dynamic = z["v"]
    require(
        dynamic.shape == (len(q) - 1, len(m.load)) and np.isfinite(dynamic).all(),
        "missing probes",
    )
    stress = np.zeros((len(m.w), 4))
    table = []
    for j, p in enumerate(q):
        if j:
            gap, _, stress, *_ = m.evaluate(h[j] - h[j - 1], stress, p, f, False)
            require(0 <= gap < 1e-9, "unbalanced")
        v = dynamic[max(0, j - 1)]
        size = np.linalg.norm(m.full(v), axis=1)
        site = int(size.argmax())
        require(
            abs(size[site] - 1.0e-8) < 1.0e-20 and abs(m.load @ v) < 1.0e-17,
            "invalid probe",
        )
        values = [
            [float(measure(m, stress, t * u)) for t in SCALES] for u in (*vectors, v)
        ]
        table.append(
            {
                "step": j,
                "load": float(p),
                "ratios": values,
                "peak": site,
                "xy": m.coords[site].tolist(),
                "body": float(m.load @ v),
            }
        )
    ratios = np.array([row["ratios"] for row in table])
    np.testing.assert_allclose(ratios[0], 1.0, rtol=0, atol=1.0e-12)
    actual, record = replay(m, file, exe, vectors, dynamic)
    delta = abs(actual - ratios[1:])
    print(key, "difference", delta.max(axis=(0, 1)), flush=True)
    require(np.isfinite(delta).all() and np.max(delta) < 1.0e-6, "work mismatch")
    for i, name in enumerate((*KEYS, "per_step")):
        hits = np.flatnonzero((ratios[:, i, :3] < -1.0e-6).all(axis=1))
        print(key, name, "negative", hits.tolist(), "end", ratios[-1, i], flush=True)
    return {
        "key": key,
        "source": digest(file),
        "directions": info,
        "sample": digest(path),
        "scales": SCALES,
        "rows": table,
        "rust": record,
        "maximum_difference": float(delta.max()),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("exe", type=Path)
    p.add_argument("key", choices=KEYS)
    p.add_argument("--save", action="store_true")
    a = p.parse_args()
    result = check(a.work, a.exe.resolve(), a.key)
    doc = HERE / f"directional-{a.key}.json"
    text = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if a.save:
        with doc.open("x", newline="\n") as fp:
            fp.write(text)
    else:
        require(
            json.loads(text) == json.loads(doc.read_bytes()), "different comparison"
        )
