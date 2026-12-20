"""Feed only nodal displacements to Rust. End stresses are for comparison."""

import subprocess
import sys
from pathlib import Path

import numpy as np


def replay(
    exe,
    file,
    F=1.35,
    *,
    expected_residuals=None,
    ordered=False,
    include_residuals=False,
):
    with np.load(file, allow_pickle=False) as a:
        n, ne, m = len(a["coords"]), len(a["cells"]), len(a["u"])
        if ne and a["cells"].shape == (ne, 8):
            order = {4: 2, 9: 3, 16: 4}.get(len(a["stress"]) // ne)
            if order is None or a["stress"].shape != (ne * order**2, 4):
                raise ValueError("unexpected quadrilateral rule")
            command = [exe, f"--q8-{order}"]
        else:
            options = {3: [], 4: ["--vertex"], 6: ["--six"], 7: ["--seven"]}
            count = len(a["stress"]) // ne if ne else 0
            if (
                count not in options
                or a["cells"].shape != (ne, 6)
                or a["stress"].shape != (ne * count, 4)
            ):
                raise ValueError("unexpected integration point count")
            command = [exe, *options[count]]
        if a.get("midpoints"):
            if len(a["stress"]) != 3 * ne:
                raise ValueError("wrong midpoint count")
            command = [exe, "--midpoints"]
        reduction = a["progress"].shape == (m, 6)
        if reduction:
            F = 0.0
        elif (
            F <= 0
            or a["progress"].shape != (m, 5)
            or ("factor" in a and a["factor"] != F)
        ):
            raise ValueError("unexpected load or strength factor")
        partitioned = "partitions" in a
        if partitioned:
            parts = a["partitions"]
            if (
                reduction
                or parts.shape != (m,)
                or parts.dtype.kind not in "iu"
                or not np.all((parts >= 1) & (parts <= 64))
            ):
                raise ValueError("invalid material subdivisions")
            command.append("--substeps")
        if ordered:
            if reduction or partitioned or len(command) != 1:
                raise ValueError("ordered replay requires fixed-strength Tri6")
            command.append("--ordered")
        offset = 2 if reduction or partitioned else 1
        values = np.zeros((m, offset + n * 2))
        values[:, 0] = a["progress"][:, 0]
        if reduction:
            values[:, 1] = a["progress"][:, 5]
        elif partitioned:
            values[:, 1] = parts
        values[:, offset:][:, a["free"]] = a["u"]
        data = b"".join(
            np.asarray(arr, dtype="<f8").tobytes()
            for arr in ([n, ne, m, F], a["coords"], a["cells"], values, a["stress"])
        )
    result = subprocess.run(command, input=data, check=True, stdout=subprocess.PIPE)
    k, p, gap, load, stress, *residuals = map(float, result.stdout.split())
    if k != m or p != values[-1, 0]:
        raise ValueError("wrong replay")
    if len(residuals) != m or max(residuals) != gap:
        raise ValueError("missing residuals")
    if expected_residuals is not None:
        np.testing.assert_allclose(residuals, expected_residuals, rtol=0, atol=2e-12)
    return {
        **({"residuals": residuals} if include_residuals else {}),
        "increments": m,
        "progress": p,
        "relative_free_residual": gap,
        "reaction_error_kn": load,
        "stress_error_kpa": stress,
    }


if __name__ == "__main__":
    for file in sys.argv[2:]:
        print(file, replay(Path(sys.argv[1]), Path(file)), flush=True)
