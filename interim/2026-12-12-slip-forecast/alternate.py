"""Independent checks on the alternate reload and the source of its jump-rate changes."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from band import make_model, P23, P7, HERE


def case(root):
    return json.loads((root / "input.json").read_text())


def ramp(problem):
    factors = {s["name"]: s["target_factor"] for s in problem["stages"]}
    return factors["reload"] - factors["reverse"]


def decompose(q, t, n, mu):
    """Split the traction change along the normal, radius and rotation."""
    pressure = -np.sum(q * n, axis=2)
    tau = q + pressure[:, :, None] * n
    cap = mu * pressure
    length = np.linalg.norm(tau, axis=2)
    assert np.all(cap > 0) and np.min(np.diff(t)) > 0
    np.testing.assert_allclose(length, cap, rtol=1e-13, atol=2e-13)
    unit = tau / length[:, :, None]
    normal = -np.diff(pressure, axis=0)[:, :, None] * n
    radius = np.diff(cap, axis=0)[:, :, None] * (unit[:-1] + unit[1:]) * 0.5
    rotation = (cap[:-1] + cap[1:])[:, :, None] * np.diff(unit, axis=0) * 0.5
    np.testing.assert_allclose(
        normal + radius + rotation, np.diff(q, axis=0), rtol=1e-13, atol=1e-13
    )
    return {
        name: np.diff(value / np.diff(t)[:, None, None], axis=0)[0]
        for name, value in zip(
            ("normal", "capacity", "rotation"), (normal, radius, rotation), strict=True
        )
    }


def calculate():
    model = make_model()
    original = case(P7 / "c01/original1024")
    root = P23 / "c01/alternate"
    record = json.loads((root / "velocity.json").read_text())
    rows = []
    for route, folder in [
        ("outer", "2026-11-28-remaining-p15"),
        ("middle", "2026-11-27-remaining-p14"),
    ]:
        problem = case(HERE.with_name(folder) / "c01/alternate" / route / "1024")
        assert problem["boundary"] == original["boundary"]
        assert problem["joint_system"]["joints"] == original["joint_system"]["joints"]
        scale = ramp(problem) / ramp(original)
        assert abs(scale - 0.675) < 1e-15
        with gzip.open(root / f"{route}-equilibria.json.gz", "rt") as f:
            samples = {r["progress"]: r for r in json.load(f)}
        for row in (x for x in record if x["route"] == route):
            p = row["point"]
            t = np.array(row["halves"])
            h = t[2] - t[0]
            # Only initial traction, sliding state, material and width enter the observer.
            start = np.array(samples[t[0]]["traction"])
            width = h * scale
            rate = model.rate(start, np.ones(len(start), bool))
            obs = model.predict(start, rate * width, width)
            proj = model.tan[p]
            forecast = 2 / h * (obs.fine.jump[p] - obs.middle.jump[p]) @ proj
            # The remaining two measurements are used only to score and explain the kink.
            q = np.array([samples[s]["traction"] for s in t])
            ref = np.array(row["velocity_change_m"])
            normal = ref / np.linalg.norm(ref)
            parts = decompose(q, t, model.n, model.mu)
            A = model.response.reshape(32, 3, 32, 3)[p]
            vectors = {
                k: np.einsum("aqi,qi->qa", A, v) @ proj for k, v in parts.items()
            }
            total = sum(vectors.values())
            np.testing.assert_allclose(
                total, row["traction_point_vectors_m"], rtol=1e-7, atol=2e-16
            )
            projected = total @ normal
            peak = int(np.argmax(projected))
            assert peak == 26
            sources = []
            for i in range(len(start)):
                terms = {k: float(v[i] @ normal * 1e9) for k, v in vectors.items()}
                sources.append(dict(point=i, **terms, total=float(projected[i] * 1e9)))
            residual = ref - total.sum(0)
            np.testing.assert_allclose(
                residual, row["equilibrium_residual_m"], atol=2e-16, rtol=0
            )
            rows.append(
                dict(
                    route=route,
                    point=p,
                    times=t.tolist(),
                    reload_factor_span=ramp(problem),
                    observed_nm=(ref * 1e9).tolist(),
                    forecast_nm=(forecast * 1e9).tolist(),
                    forecast_error_nm=float(np.linalg.norm(ref - forecast) * 1e9),
                    maximum_traction_error_kpa=float(
                        max(
                            abs(q[1] - obs.middle.traction).max(),
                            abs(q[2] - obs.fine.traction).max(),
                        )
                    ),
                    equilibrium_residual_nm=float(np.linalg.norm(residual) * 1e9),
                    dominant_source=peak,
                    contributions_nm=sources,
                )
            )
    assert len(rows) == 4
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = calculate()
    for r in result:
        print(r["route"], r["point"], r["forecast_error_nm"], r["contributions_nm"][26])
    with args.output.open("x", encoding="utf-8", newline="\n") as f:
        print(json.dumps(result, indent=2, allow_nan=False), file=f)
