"""Replay equilibria and local material probes from nodal displacements in Rust."""

import argparse
import hashlib
import json
import subprocess

from drift import HERE, F, Path, Solver, np, read, require, run, update


def compare(exe, source, check, *, corrected=None, part=None, index=None):
    with np.load(source) as z:
        raw = z["u"]
        n = len(z["coords"])
        count = len(raw)
        if corrected is not None:
            require(
                index == count
                and corrected.shape == raw[-1].shape
                and part in (2, 4, 8, 16, 32, 64),
                "wrong endpoint",
            )
            raw[-1] = corrected
        opt = 2 if corrected is not None else 1
        data = np.zeros((count, 2 * n + opt))
        data[:, 0] = z["progress"][:, 0]
        data[:, opt:][:, z["free"]] = raw
        if opt == 2:
            data[:, 1] = 1
            data[-1, 1] = part
        buf = b"".join(
            np.asarray(a, dtype="<f8").tobytes()
            for a in (
                [n, len(z["cells"]), count, F],
                z["coords"],
                z["cells"],
                data,
                check,
            )
        )
    args = [exe, "--ordered", "--local-check" if opt == 1 else "--substeps"]
    p = subprocess.run(args, input=buf, stdout=subprocess.PIPE, check=True)
    length, load, peak, reaction, error, *values = map(float, p.stdout.split())
    require(
        length == count
        and load == data[-1, 0]
        and max(values[:count]) == peak
        and 0 <= peak < 1e-9
        and 0 <= error < 1e-8
        and 0 <= reaction < 1e-6,
        "incorrect independent replay",
    )
    return (
        {
            "increments": count,
            "progress": load,
            "relative_free_residual": peak,
            "reaction_error_kn": reaction,
            "stress_error_kpa": error,
        },
        np.asarray(values[:count]),
        np.asarray(values[count:]),
    )


def probe(exe, key, source, rows):
    with np.load(source) as z:
        result, residual, probe = compare(exe, source, z["stress"])
    want = np.asarray(
        [[t["mid"], *[v for a in t["samples"][1:] for v in a[:2]]] for t in rows]
    )
    field = probe.reshape((len(rows), 8))[:, [0, 2, 3, 4, 5, 6, 7]]
    np.testing.assert_allclose(
        residual, [t["samples"][0][0] for t in rows], atol=2e-12, rtol=0
    )
    np.testing.assert_allclose(field[:, 0:1], want[:, 0:1], atol=2e-12, rtol=0)
    np.testing.assert_allclose(field[:, 1::2], want[:, 1::2], atol=2e-12, rtol=0)
    np.testing.assert_allclose(field[:, 2::2], want[:, 2::2], atol=1e-8, rtol=0)
    print("verified local", key, result, flush=True)
    return result


def restore(work, exe, key, source, rows, parts):
    m = Solver()
    q, h, _ = read(m, source)
    idx = len(q) - 1
    _, _, u, s = m.prefix(source, idx - 1, F)
    answers = []
    last = h[idx]
    for n in parts:
        path = work / f"local-{key}-{idx}-{n}.npz"
        with np.load(path) as z:
            require(int(z["n"]) == n and int(z["index"]) == idx, "changed case")
            total = z["u"]
        strain = (m.B @ (total - u)).reshape(-1, 3)
        stress = update(s, strain, F, n, tangent=False)[0]
        force = m.BT @ (m.w * stress[:, :3]).ravel() - q[idx] * m.load
        gap = float(np.linalg.norm(force) / m.norm)
        require(gap < 1e-9, "unbalanced endpoint")
        result, residual, other = compare(
            exe, source, stress, corrected=total, part=n, index=idx
        )
        np.testing.assert_allclose(
            residual,
            [t["samples"][0][0] for t in rows[:-1]] + [gap],
            atol=2e-12,
            rtol=0,
        )
        require(not other.size, "unexpected diagnostics")

        def diff(v, field=total):
            return float(np.linalg.norm(m.full(field - v), axis=1).max() * 1000)

        answers.append(
            {
                "parts": n,
                "gap": gap,
                "rust": result,
                "previous_mm": diff(last),
                "original_mm": diff(h[idx]),
                "increment_mm": diff(u),
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            }
        )
        last = total
        print("verified solution", n, answers[-1], flush=True)
    return answers


def verify(work, exe, key, parts):
    source = work / f"{key}.npz"
    doc = run(work, key)
    doc["rust"] = probe(exe, key, source, doc["rows"])
    doc["corrected"] = (
        restore(work, exe, key, source, doc["rows"], parts) if parts else []
    )
    return doc


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("key", choices=("baseA", "deep"))
    cli.add_argument("--out", type=Path)
    cli.add_argument("--parts", nargs="*", type=int)
    a = cli.parse_args()
    path = HERE / f"local-{a.key}.json"
    if a.out:
        result = verify(a.work, a.exe, a.key, a.parts or [])
        with a.out.open("x", newline="\n") as fp:
            json.dump(result, fp, indent=2, allow_nan=False)
            fp.write("\n")
    else:
        prev = json.loads(path.read_bytes())
        result = verify(
            a.work, a.exe, a.key, [row["parts"] for row in prev["corrected"]]
        )
        require(result == prev, "changed local response")
