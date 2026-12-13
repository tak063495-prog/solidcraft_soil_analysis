"""Physical free-DOF effects of the archived P20 predictor probes, without a solve."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from assembly_inputs import REMAINING, TRACKED, TRIALS, load, load_at_predictor
from batch import HERE, require, save

# Every contraction of the archived binary64 inputs lies on this lattice.
# Check every shift so new inputs cannot silently round a contribution to zero.
BITS = 4608
FIELD_BITS = 80
SCALE = 1 << BITS


def lift(values, bits=None):
    parts = [float(v).as_integer_ratio() for v in values.flat]
    need = max(d.bit_length() - 1 for _, d in parts)
    if bits is None:
        bits = need
    require(bits >= need, "insufficient precision for binary input")
    raw = [p << (bits + 1 - d.bit_length()) for p, d in parts]
    return np.array(raw, dtype=object).reshape(values.shape), bits


def elements(geom):
    b, nb = lift(geom["b"])
    w, nw = lift(geom["weights"])
    free = geom["free"]
    index = np.full(int(max(free.max(), geom["dofs"].max())) + 1, -1)
    index[free] = np.arange(len(free))
    for e, ids in enumerate(index[geom["dofs"]]):
        keep = ids >= 0
        target = ids[keep]
        require(len(np.unique(target)) == len(target), "aliased element columns")
        yield target, b[e][:, :, keep], w[e], nb, nw


def norm2(array):
    return int(np.sum(array * array))


def assemble(n, blocks, exponents, field):
    """Return integer force, tangent and squared norms before scattering."""
    require(field.dtype == object and field.shape == (len(exponents), 42), "field")
    force = np.zeros(n, dtype=object)
    tangent = np.zeros((n, n), dtype=object)
    f2, k2 = [], []
    offset = 0
    for target, b, w, nb, nw in blocks:
        size = len(w)
        data = field[offset : offset + size]
        # Positive compression. The stored algorithmic tangent is column-major.
        stress = data[:, :6, None]
        c = data[:, 6:].reshape(size, 6, 6).transpose(0, 2, 1)
        bt = b.transpose(0, 2, 1)
        local_f = -(bt @ stress)[:, :, 0]
        local_k = bt @ (c @ b)
        indices = np.ix_(target, target)
        for q in range(size):
            shift = BITS + int(exponents[offset + q]) - FIELD_BITS - nw - 2 * nb
            require(shift >= 0, "insufficient precision for physical scale")
            f = local_f[q] * w[q]
            k = local_k[q] * w[q]
            f2.append(norm2(f) << (2 * (shift + nb)))
            k2.append(norm2(k) << (2 * shift))
            force[target] += f << (shift + nb)
            tangent[indices] += k << shift
        offset += size
    require(offset == len(exponents), "quadrature coverage")
    return force, tangent, f2, k2


def magnitude(squared):
    return math.sqrt(squared / (SCALE * SCALE))


def log_ratio(a, b):
    return None if a == 0 else (math.log2(a) - math.log2(b)) * math.log10(2) / 2


def contributions(squares, assembled, exponents):
    """The triangle inequality bounds the effect of discarding the tiny subset."""
    order = sorted(range(len(squares)), key=squares.__getitem__, reverse=True)
    small = [i for i, exp in enumerate(exponents) if exp < -1074]
    peak = max((squares[i] for i in small), default=0)
    return {
        "largest_points": [
            {"point": i, "norm": magnitude(squares[i])} for i in order[:5]
        ],
        "small_point_log10_ratios": {
            str(i): log_ratio(squares[i], assembled) for i in small
        },
        "small_sum_log10_upper": log_ratio(peak * len(small) ** 2, assembled),
    }


def trial(
    blocks, exp, fields, external, scale, recorded, *, modes=(1, "selected", 16, 128)
):
    n = len(external)
    ref, _ = lift(fields[256], FIELD_BITS)
    f, k, _, _ = assemble(n, blocks, exp, ref)
    residual = lift(external, BITS)[0] - f
    residual2, tangent2 = norm2(residual), norm2(k)
    result = {
        "load_norm_kn": scale,
        "recorded_original_relative_force": recorded,
        "reference_relative_force": magnitude(residual2) / scale,
        "reference_tangent_norm_kn_m": magnitude(tangent2),
        "modes": {},
    }
    for mode in modes:
        # Subtract the integers before contraction, including for mixed exponents.
        delta = lift(fields[mode], FIELD_BITS)[0] - ref
        df, dk, f2, k2 = assemble(n, blocks, exp, delta)
        a, b = norm2(df), norm2(dk)
        relative_force = magnitude(norm2(residual - df)) / scale
        if mode == 1:
            require(abs(relative_force - recorded) < 2e-15, "P20 force mismatch")
        result["modes"][str(mode)] = {
            "relative_force": relative_force,
            "force_diff_kn": magnitude(a),
            "force_diff_over_load": magnitude(a) / scale,
            "force_diff_over_residual": math.sqrt(a / residual2),
            "tangent_diff_kn_m": magnitude(b),
            "tangent_diff_over_tangent": math.sqrt(b / tangent2),
            "force": contributions(f2, a, exp),
            "tangent": contributions(k2, b, exp),
        }
    return result


def report(inputs, archives, small, remaining):
    geom, exponents, values, ledger = load(inputs, archives, small, remaining)
    blocks = list(elements(geom))
    result = {
        "tracked_report_sha256": TRACKED,
        "other_report_sha256": REMAINING,
        "physical_fraction_bits": BITS,
        "points_per_trial": int(exponents.shape[1]),
        "free_dofs": len(geom["free"]),
        "reference_factor": 256,
        "trials": {},
    }
    for i, t in enumerate(TRIALS):
        start = load_at_predictor(geom, *ledger[t])
        result["trials"][str(t)] = trial(
            blocks, exponents[i], {f: x[i] for f, x in values.items()}, *start
        )
        print("checked predictor", t, flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("inputs", "archives", "small", "remaining"):
        parser.add_argument(arg, type=Path)
    parser.add_argument(
        "--save", type=Path, help="create a fresh report instead of verifying"
    )
    args = parser.parse_args()
    data = report(args.inputs, args.archives, args.small, args.remaining)
    if args.save:
        save(args.save, data)
    else:
        require(
            data == json.loads((HERE / "assembly.json").read_bytes()), "report mismatch"
        )
    print("verified", len(data["trials"]), "predictors")


if __name__ == "__main__":
    main()
