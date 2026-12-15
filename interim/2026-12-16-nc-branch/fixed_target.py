"""Solve the rejected load target with a scalar search on a displacement plane.

Every probe of one target starts from the same material history. Optional
prior, independently equilibrated steps extend only the diagnostic path.
An equilibrium of the diagnostic map does not modify the durable job.
"""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from branch_trace import advance, read, save, send, setup, verify
from orientation import certify


def run(job, driver, folder, *history):
    geo, _ = verify(job)
    data = read(job / "incomplete.json")
    params, lam, normal, force, hold, ids, u, assemble, check = setup(job)
    a = data["attempts"][-1]
    assert (
        not a["accepted"]
        and a["progress_from"] == lam
        and a["committed_state_unchanged_on_rejection"]
    )
    target = a["progress_to"]
    assert 0 < target - lam <= 2**-22
    info = {
        "origin": lam,
        "target": target,
        "source": read(job / "status.json")["artifact_sha256"],
        "driver": hashlib.sha256(driver.read_bytes()).hexdigest(),
        "probes": [],
    }
    for previous in history:
        ref = read(previous / "report.json")
        seed = read(previous / "fixed.json")
        digest = hashlib.sha256((previous / "fixed.json").read_bytes()).hexdigest()
        assert ref["outcome"] == "equilibrium" and digest == ref["snapshot"]
        assert ref.get("previous") == info.get("previous")
        assert ref["origin"] == lam and ref["target"] == target == seed["progress"]
        assert ref["source"] == info["source"] and ref["driver"] == info["driver"]
        assert check(target, seed["active_states"]) <= 1e-11
        next_u = np.array(seed["displacement_m"]).ravel()
        du = next_u - u
        assert np.count_nonzero(du) == np.count_nonzero(du[ids])
        assert geo.evaluate(next_u)["lower"] > 0
        normal = np.r_[du[ids], target - lam]
        normal /= np.linalg.norm(normal)
        # The assembly uses only the displacement increment. Carry the
        # equilibrated point history as the origin of this next step.
        params["states"] = seed["active_states"]
        u = next_u
        lam, target = target, target + 2**-22
        info.update(origin=lam, target=target, previous=digest)
    folder.mkdir()
    with subprocess.Popen(
        [driver], stdin=subprocess.PIPE, stdout=subprocess.PIPE
    ) as proc:
        send(proc, params)

        def probe(size):
            send(proc, "reset")
            result = advance(proc, assemble, normal, size, lam, hold, ids, force)
            if result is None:
                raise ValueError(f"projection failed at {size}")
            delta, row = result
            info["probes"].append(row)
            return row["progress"] - target, delta

        left, x = 0.0, lam - target
        for i in range(1, 81):
            right = i * 0.0001
            y, delta = probe(right)
            if y >= 0:
                break
            if y < x:
                info["outcome"] = "turned_below_target"
                break
            left, x = right, y
        else:
            raise ValueError("no crossing or turn observed in the search range")
        if y >= 0:
            for _ in range(28):
                step = left - x * (right - left) / (y - x)
                z, delta = probe(step)
                if abs(z) < 5e-13:
                    break
                if z > 0:
                    right, y = step, z
                else:
                    left, x = step, z
            else:
                raise ValueError("unresolved bracket")
            # Re-evaluate at the rounded total displacement that would be
            # stored, retaining the last validated subdivision, at fixed load.
            updated = u.copy()
            updated[ids] += delta[:-1]
            internal, _, parts, strain = assemble(proc, (updated - u)[ids])
            f = force(target)
            r = float(np.linalg.norm(f[ids] - internal) / max(1, np.linalg.norm(f)))
            assert r <= 1e-11 and strain <= 0.02
            send(proc, "commit")
            send(proc, "states")
            states = json.loads(proc.stdout.readline())
            err = check(target, states)
            assert err <= 1e-11
            save(
                folder,
                "fixed.json",
                {
                    "progress": target,
                    "displacement_m": updated.reshape(-1, 3).tolist(),
                    "active_states": states,
                    "force": r,
                    "reassembled": err,
                },
            )
            state = data["last_committed"]
            orientation = certify(
                read(job / "inputs/mesh.json"),
                state["active_elements"],
                updated.reshape(-1, 3),
            )
            assert (
                orientation["orientation"] == "positive"
                and geo.evaluate(updated)["lower"] > 0
            )
            info.update(
                outcome="equilibrium",
                force=r,
                reassembled=err,
                geometry=orientation,
                strain=strain,
                partitions=parts,
                position=step,
                snapshot=hashlib.sha256(
                    (folder / "fixed.json").read_bytes()
                ).hexdigest(),
            )
        proc.stdin.close()
        if proc.wait():
            raise ValueError("material driver failed")
    save(folder, "report.json", info)
    print(
        info["outcome"],
        target,
        max(s["progress"] for s in info["probes"]),
        info.get("reassembled"),
    )


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
