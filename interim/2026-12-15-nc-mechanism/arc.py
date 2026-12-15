"""Moving-plane continuation from a failed NC excavation. Diagnostic only."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from verify_high_order import internal, physical, prepare


def read(path):
    return json.loads(path.read_bytes())


def send(proc, value):
    msg = value if isinstance(value, str) else json.dumps(value, allow_nan=False)
    proc.stdin.write(msg.encode() + b"\n")
    proc.stdin.flush()


def setup(job):
    status = read(job / "status.json")
    assert status["state"] == "failed"
    assert (
        hashlib.sha256((job / "incomplete.json").read_bytes()).hexdigest()
        == status["artifact_sha256"]
    )
    mesh = read(job / "inputs/mesh.json")
    data = read(job / "incomplete.json")
    assert not data["complete"]
    binding = read(job / "job.json")["binding"]
    assert data["provenance"] == binding["identity"]
    for name, expected in binding["files_sha256"].items():
        assert hashlib.sha256((job / name).read_bytes()).hexdigest() == expected
    assert read(job / "inputs/case.json")["boundary"]["constraints"] == [
        {"node_set": "bottom", "direction": row, "value_m": 0.0}
        for row in np.eye(3).tolist()
    ]
    assert data["case"]["stages"][-1]["kind"] == "excavate"
    assert data["case"]["stages"][-1]["remaining_surface_pressure_kpa"] == 0
    assert (
        set(mesh["node_sets"]["bottom"])
        == set(np.flatnonzero(np.array(mesh["nodes"])[:, 2] == 0))
        or len(mesh["node_sets"]["bottom"]) == 9
    )
    state = data["last_committed"]
    assert state["stage_index"] == 3 and state["boundary_factor"] == 0
    saved = [read(p) for p in job.glob("recovery-checkpoint-*.json")]
    assert all(entry["identity"] == data["provenance"] for entry in saved)
    old = max(
        (
            s
            for entry in saved
            if (s := entry["run"]["last_committed"])["stage_progress"]
            < state["stage_progress"]
        ),
        key=lambda row: row["stage_progress"],
    )
    active = np.array(state["active_elements"])
    assert old["stage_index"] == 3 and old["active_elements"] == active.tolist()
    assert state["joints"] == data["frames"][2]["state"]["joints"]
    live = np.flatnonzero(active)
    cells = np.array(mesh["tetrahedra10"])[live]
    nodes = np.unique(cells)
    free = np.setdiff1d(nodes, mesh["node_sets"]["bottom"])
    ids = (free[:, None] * 3 + np.arange(3)).ravel()
    geom, offset = prepare(mesh, data["integration_points"])
    per_element = mesh["quadrature_order"] ** 3
    assert per_element in (27, 64, 125) and np.all(np.diff(offset) == per_element)
    gp = (offset[live, None] + np.arange(per_element)).ravel()
    B = np.array([geom[e]["b"] for e in live])
    weights = np.array([geom[e]["weight"] for e in live])
    assert all(
        np.array_equal(geom[e]["nodes"], c) for e, c in zip(live, cells, strict=True)
    )
    dofs = (3 * cells[:, :, None] + np.arange(3)).reshape(-1, 30)
    ground = data["ground"]
    (law,) = [m["mcc"] for m in ground["materials"] if m["id"] == 1]
    assert all(state["element_material_ids"][e] == 1 for e in live)
    settings = data["case"]["settings"]
    assert (
        settings["mcc_midpoint_refinement"]
        and settings["mcc_integration"] == "midpoint"
    )
    params = {
        "law": dict(law, integration="midpoint"),
        "states": [state["material_states"][i] for i in gp],
        "maximum_substep": settings["material_maximum_substep"],
        "strain_limit": settings["mcc_trial_strain_limit"],
    }
    base = physical(mesh, ground, active, 0, True)[0].ravel()
    hold = np.array(data["excavation_audits"][0]["initial_holding_load_kn"])
    lam = state["stage_progress"]

    def force(x):
        return base + (1 - x) * hold

    def check(x, states):
        stress = state["material_states"].copy()
        for i, s in zip(gp, states, strict=True):
            stress[i] = s
        f, y = internal(
            mesh, ground, stress, active, geom, offset, state["element_material_ids"]
        )
        target = force(x)
        rel = np.linalg.norm((target - f.ravel())[ids]) / max(1, np.linalg.norm(target))
        assert rel <= 1e-8 and y <= 1e-8
        return float(rel)

    for s in [state, old]:
        np.testing.assert_allclose(
            force(s["stage_progress"]), s["applied_nodal_load_kn"], atol=3e-12, rtol=0
        )
    assert check(lam, params["states"]) < 1e-8
    u = np.array(state["displacement_m"]).ravel()
    direction = np.r_[
        (u - np.array(old["displacement_m"]).ravel())[ids], lam - old["stage_progress"]
    ]
    direction /= np.linalg.norm(direction)

    def assemble(proc, du):
        full = np.zeros_like(u)
        full[ids] = du
        strain = -np.einsum("eqij,ej->eqi", B, full[dofs])
        count = gp.size
        send(proc, strain.reshape(count, 6).tolist())
        line = proc.stdout.readline()
        if line.strip() == b"retry":
            return None
        maximum = int(line)
        result = np.frombuffer(proc.stdout.read(42 * count * 8), dtype="<f8").reshape(
            len(live), per_element, 42
        )
        stress = result[:, :, :6]
        tangent = (
            result[:, :, 6:].reshape(len(live), per_element, 6, 6).swapaxes(-1, -2)
        )
        f = -np.einsum("eqai,eqa,eq->ei", B, stress, weights)
        k = (B.swapaxes(-1, -2) @ tangent @ B * weights[:, :, None, None]).sum(axis=1)
        internal_force = np.zeros_like(u)
        np.add.at(internal_force, dofs, f)
        stiffness = np.zeros((len(u), len(u)))
        np.add.at(stiffness, (dofs[:, :, None], dofs[:, None, :]), k)
        return (
            internal_force[ids],
            stiffness[np.ix_(ids, ids)],
            maximum,
            float(abs(strain).sum(axis=2).max()),
        )

    return params, lam, direction, force, hold, ids, u, assemble, check


def run(job, exe, ds, count, folder):
    params, lam, normal, force, hold, ids, u, assemble, check = setup(job)
    assert 0 < ds <= 0.001 and 1 <= count <= 2000
    folder.mkdir()
    trace = folder / "points.jsonl"
    print("start", lam, len(ids), "dlam/ds", normal[-1], flush=True)
    with (
        subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc,
        trace.open("x") as out,
    ):
        send(proc, params)
        try:
            for index in range(count):
                step = ds
                for cut in range(9):
                    delta = step * normal
                    worst = 0.0
                    for it in range(16):
                        x = lam + delta[-1]
                        ev = assemble(proc, delta[:-1])
                        if ev is None or not 0 <= x <= 1:
                            break
                        internal_force, k, partitions, strain = ev
                        target = force(x)
                        r = target[ids] - internal_force
                        rel = np.linalg.norm(r) / max(1, np.linalg.norm(target))
                        arc = step - normal @ delta
                        if rel <= 1e-11 and abs(arc) <= 1e-12:
                            break
                        mat = np.vstack(
                            (np.column_stack((k, hold[ids])), 100.0 * normal)
                        )
                        rhs = np.r_[r, 100.0 * arc]
                        sol = np.linalg.solve(mat, rhs)
                        err = np.linalg.norm(mat @ sol - rhs) / max(
                            np.linalg.norm(rhs), 1e-30
                        )
                        if not np.isfinite(err) or err > 1e-10:
                            break
                        worst = max(worst, err)
                        delta += sol
                    else:
                        send(proc, "reset")
                        step *= 0.5
                        continue
                    if (
                        ev is not None
                        and 0 <= x <= 1
                        and rel <= 1e-11
                        and abs(arc) <= 1e-12
                    ):
                        break
                    send(proc, "reset")
                    step *= 0.5
                else:
                    raise ValueError("no converged local continuation point")
                if delta[-1] < 0 < normal[-1] and index > 0:
                    send(proc, "states")
                    peak = json.loads(proc.stdout.readline())
                    (folder / f"turn-{index}.json").write_text(
                        json.dumps(
                            {
                                "progress": lam,
                                "displacement_m": u.reshape(-1, 3).tolist(),
                                "active_states": peak,
                                "reassembled": check(lam, peak),
                            },
                            allow_nan=False,
                        )
                    )
                send(proc, "commit")
                u[ids] += delta[:-1]
                lam = x
                normal = delta / np.linalg.norm(delta)
                row = {
                    "index": index,
                    "progress": lam,
                    "step": step,
                    "cuts": cut,
                    "newton": it,
                    "force": rel,
                    "arc": abs(arc),
                    "linear": worst,
                    "partitions": partitions,
                    "max_strain": strain,
                    "slope": normal[-1],
                    "det_sign": np.linalg.slogdet(k)[0],
                    "sigma_min": np.linalg.svd(k, compute_uv=False)[-1],
                }
                out.write(json.dumps(row, allow_nan=False) + "\n")
                out.flush()
                if index % 10 == 0 or index == count - 1:
                    print(index, lam, normal[-1], flush=True)
            send(proc, "states")
            states = json.loads(proc.stdout.readline())
            final = {
                "progress": lam,
                "displacement_m": u.reshape(-1, 3).tolist(),
                "active_states": states,
                "reassembled": check(lam, states),
            }
            (folder / "final.json").write_text(json.dumps(final, allow_nan=False))
        finally:
            proc.stdin.close()
        if proc.wait():
            raise RuntimeError("material driver failed")


if __name__ == "__main__":
    run(
        Path(sys.argv[1]),
        sys.argv[2],
        float(sys.argv[3]),
        int(sys.argv[4]),
        Path(sys.argv[5]),
    )
