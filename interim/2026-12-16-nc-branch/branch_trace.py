"""Track the NC-01 equilibrium path without promoting arc samples to staged results."""

import hashlib
import json
import math
import subprocess
import sys
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
from orientation import certify

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "2026-12-15-nc-mechanism"))
from arc import read, send, setup
from fem_reference import EDGES, basis
from nc_excavation_cases import inputs


class Geometry:
    """Check det(d(x+u)/dx) on each straight parent using its cubic Bernstein form."""

    def __init__(self, mesh, active):
        self.elements = np.flatnonzero(active)
        self.cells = np.array(mesh["tetrahedra10"])[active]
        coords = np.array(mesh["nodes"])[self.cells]
        for k, (a, b) in enumerate(EDGES):
            np.testing.assert_array_equal(
                coords[:, 4 + k], (coords[:, a] + coords[:, b]) / 2
            )
        m = np.array(
            [
                np.bincount(index, minlength=4)
                for index in combinations_with_replacement(range(4), 3)
            ]
        )
        pts = m / 3
        scale = np.array([6 / math.prod(math.factorial(int(i)) for i in t) for t in m])
        transform = np.prod(pts[:, None, :] ** m[None, :, :], axis=-1) * scale
        self.inv = np.linalg.inv(transform)
        self.pts = pts
        self.g = basis(pts[:, 1:])[1]
        self.g0 = (coords[:, 1:4] - coords[:, 0:1]).transpose(0, 2, 1)
        self.base = np.linalg.det(self.g0)
        assert np.all(self.base > 0)

    def evaluate(self, u):
        d = u.reshape(-1, 3)[self.cells]
        j = self.g0[:, None] + d[:, None].swapaxes(2, 3) @ self.g
        samples = np.linalg.det(j) / self.base[:, None]
        controls = samples @ self.inv.T
        i, k = np.unravel_index(samples.argmin(), samples.shape)
        return {
            "min_j": float(samples[i, k]),
            "lower": float(controls.min()),
            "element": int(self.elements[i]),
            "location": int(k),
        }


def verify(job):
    if not __debug__:
        raise RuntimeError("numerical checks require assertions")
    mesh = read(job / "inputs/mesh.json")
    state = read(job / "incomplete.json")["last_committed"]
    assert sum(state["active_elements"]) == 48 and len(state["active_elements"]) == 96
    assert mesh["quadrature_order"] in (3, 4, 5)
    actual = (
        dict(mesh, quadrature_order=3),
        read(job / "inputs/ground.json"),
        read(job / "inputs/case.json"),
    )
    matches = [
        (key, half)
        for key in ("original", "bottom")
        for half in (False, True)
        if inputs(key, half=half) == actual
    ]
    assert len(matches) == 1, (
        "Only the original and full-bottom NC-01 cases are supported"
    )
    return Geometry(mesh, np.array(state["active_elements"])), matches[0]


def advance(proc, assemble, normal, step, lam, hold, ids, force):
    delta = step * normal
    worst = 0.0
    for it in range(16):
        x = lam + delta[-1]
        if not 0 <= x <= 1:
            return None
        ev = assemble(proc, delta[:-1])
        if ev is None:
            return None
        internal, k, partitions, strain = ev
        target = force(x)
        r = target[ids] - internal
        rel = np.linalg.norm(r) / max(1, np.linalg.norm(target))
        arc = step - normal @ delta
        if rel <= 1e-11 and abs(arc) <= 1e-12:
            return delta, {
                "progress": x,
                "step": step,
                "newton": it,
                "force": rel,
                "arc": abs(arc),
                "linear": worst,
                "max_partitions": partitions,
                "max_strain": strain,
                "sign": np.linalg.slogdet(k)[0],
            }
        mat = np.vstack((np.column_stack((k, hold[ids])), 100.0 * normal))
        rhs = np.r_[r, 100.0 * arc]
        try:
            sol = np.linalg.solve(mat, rhs)
        except np.linalg.LinAlgError:
            return None
        err = np.linalg.norm(mat @ sol - rhs) / max(np.linalg.norm(rhs), 1e-30)
        if not np.isfinite(err) or err > 1e-10:
            return None
        worst = max(worst, err)
        delta += sol
    return None


def save(folder, name, value):
    with (folder / name).open("x", encoding="utf-8", newline="\n") as f:
        json.dump(value, f, allow_nan=False)
        f.write("\n")


def run(job, exe, ds, count, folder):
    geo, case = verify(job)
    params, lam, normal, force, hold, ids, u, assemble, check = setup(job)
    assert 0 < ds <= 0.006 and 1 <= count <= 5000
    folder.mkdir()
    save(
        folder,
        "input.json",
        {
            "case": case,
            "job_id": read(job / "job.json")["job_id"],
            "source": read(job / "status.json")["artifact_sha256"],
            "driver": hashlib.sha256(Path(exe).read_bytes()).hexdigest(),
            "ds": ds,
            "origin": lam,
            "geometry": geo.evaluate(u),
        },
    )
    length = 0.0
    with (
        subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc,
        (folder / "path.jsonl").open("x") as out,
    ):
        send(proc, params)

        def snapshot(name):
            send(proc, "states")
            states = json.loads(proc.stdout.readline())
            save(
                folder,
                name,
                {
                    "progress": lam,
                    "distance": length,
                    "displacement_m": u.reshape(-1, 3).tolist(),
                    "active_states": states,
                    "reassembled": check(lam, states),
                },
            )

        try:
            stop = "point_budget"
            for number in range(1, count + 1):
                step = ds
                for cut in range(18):
                    trial = advance(proc, assemble, normal, step, lam, hold, ids, force)
                    if trial is not None:
                        delta, row = trial
                        candidate = u.copy()
                        candidate[ids] += delta[:-1]
                        probe = geo.evaluate(candidate)
                        if probe["min_j"] > 0 and probe["lower"] <= 0:
                            # A negative control coefficient is not an inversion.
                            # Stop if positivity cannot be resolved at this step.
                            mesh = read(job / "inputs/mesh.json")
                            mask = np.zeros(len(mesh["tetrahedra10"]), dtype=bool)
                            mask[geo.elements] = True
                            proof = certify(mesh, mask, candidate.reshape(-1, 3))
                            if proof["orientation"] != "positive":
                                raise ValueError(
                                    "Unresolved element orientation between samples"
                                )
                            probe["lower"] = proof["lower"]
                        if probe["min_j"] > 0 or step <= 1.0e-7:
                            break
                    send(proc, "reset")
                    step *= 0.5
                else:
                    stop = "cutback"
                    break
                if probe["min_j"] <= 0:
                    snapshot("before.json")
                    stop = "inversion"
                if delta[-1] * normal[-1] < 0 and number > 1:
                    snapshot(f"turn-{number - 1}.json")
                send(proc, "commit")
                u[:] = candidate
                lam = row["progress"]
                length += float(np.linalg.norm(delta))
                normal = delta / np.linalg.norm(delta)
                row.update(
                    probe, number=number, distance=length, slope=normal[-1], cuts=cut
                )
                out.write(json.dumps(row, allow_nan=False) + "\n")
                out.flush()
                if number % 25 == 0 or cut:
                    print(number, length, lam, normal[-1], probe["min_j"], flush=True)
                if stop == "inversion":
                    # This final equilibrium is a witness in the linearized equations only.
                    break
            snapshot("final.json")
            save(
                folder,
                "status.json",
                {"reason": stop, "progress": lam, "length": length},
            )
            print(stop, length, lam, flush=True)
        finally:
            proc.stdin.close()
        if proc.wait():
            raise RuntimeError("MCC driver failed")


if __name__ == "__main__":
    run(
        Path(sys.argv[1]),
        sys.argv[2],
        float(sys.argv[3]),
        int(sys.argv[4]),
        Path(sys.argv[5]),
    )
