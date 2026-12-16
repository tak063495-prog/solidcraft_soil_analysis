"""Partition the exact P4 history integral. Recombine in original tree order."""

from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from math import isqrt

import numpy as np
from first_slip import UNIT
from normal_rational import basis, split
from selective_integral import substitute
from slip_chain import invoke, validate


def inside(c):
    x, y, p = c
    return np.all(4 * (x * x + y * y) <= 9 * p * p)


def partition(history, depth, leaves):
    first = next((i for i, c in enumerate(history) if not inside(c)), None)
    if first is None:
        return None
    tail = history[first:]
    if depth == 0:
        leaves.append(tail)
        return len(leaves) - 1
    return len(tail), [
        partition([c @ op.T // 16 for c in tail], depth - 1, leaves) for op in split()
    ]


def combine(node, answers):
    if node is None:
        return 1, 0, np.zeros((2, 15), object)
    if isinstance(node, int):
        return answers[node]
    count, children = node
    bound = 0
    visits = 1
    total = np.zeros((2, 15), object)
    for op, child in zip(split(), children, strict=True):
        n, error, moments = combine(child, answers)
        visits += n
        bound += error + 3 * count
        total += moments @ op
    return visits, (bound + 3) // 4 + 30, total // 64


def tiled_rows(rows, weights, *, tile=32):
    """Sum the right-index maxima, keeping all left indices until the end."""
    n = len(weights)
    if type(tile) is not int or not 1 <= tile <= 64:
        raise ValueError("invalid tile size")
    if rows.shape != (n, 15, 25) or weights.shape != (n,):
        raise ValueError("invalid projection shape")
    result = np.zeros((n, 15), object)
    for i in range(0, n, tile):
        a = slice(i, min(i + tile, n))
        left = rows[a].reshape(-1, 25)
        for j in range(i, n, tile):
            b = slice(j, min(j + tile, n))
            right = rows[b].reshape(-1, 25)
            values = abs(left @ right.T).reshape(a.stop - i, 15, b.stop - j, 15)
            result[a] += values.max(axis=3).astype(object) @ weights[b]
            if i != j:
                # Reverse the block, taking the maximum over the OTHER index.
                reverse = values.max(axis=1).transpose(1, 2, 0)
                result[b] += reverse.astype(object) @ weights[a]
    return result


def gram_square(parts, total, *, count=128):
    """Bound the squared nodal sum, before pairing, with patch inner products.

    Start with the column-wise estimate for all patches. Replace only the
    terms internal to the selected subset. This also bounds working memory
    when the occupied patch count is large. With count=None process every
    patch in square tiles, keeping only the weighted row sums.
    """
    if count is not None and (type(count) is not int or not 1 <= count <= 128):
        raise ValueError("invalid group size")
    if total.shape != (25,) or any(type(x) is not int or x < 0 for x in total):
        raise ValueError("invalid column totals")
    if not parts:
        return total @ total
    group = sorted(parts, key=lambda p: p[0] * max(abs(p[1]).flat), reverse=True)[
        :count
    ]
    n = len(group)
    weights = np.array([p[0] for p in group], object)
    rows = np.stack([p[1] for p in group]).astype(object)
    if (
        rows.shape != (n, 15, 25)
        or min(weights) < 0
        or any(type(x) is not int for x in weights)
        or any(type(x) is not int for x in rows.flat)
    ):
        raise ValueError("invalid integer projection")
    # Use signed 64-bit products only if every partial dot product,
    # including its absolute value, fits. The error weights stay unbounded.
    if 25 * max(abs(rows).flat) ** 2 <= 2**63 - 1:
        rows = rows.astype(np.int64)
    maxima = abs(rows).max(axis=1).astype(object)
    columns = weights @ maxima
    if np.any(columns > total):
        raise ValueError("inconsistent projection sum")
    matrix = rows.reshape(15 * n, 25)
    # Keep the left basis index fixed while summing over right patches.
    # Different maximizing left indices cannot all receive the full weight.
    if count is None:
        by_row = tiled_rows(rows, weights)
    else:
        gram = abs(matrix @ matrix.T).reshape(n, 15, n, 15)
        by_row = gram.max(axis=3).astype(object) @ weights
    improved = weights @ by_row.max(axis=1)
    if not 0 <= improved <= columns @ columns:
        raise ValueError("inconsistent Gram product")
    return total @ total - columns @ columns + improved


def load_radius(roots, answers, result, depth, indices, *, gram=False, witness=None):
    """Bound the vector load using the test functions of each occupied patch.

    Each reported child error bounds the sum of Euclidean moment errors.
    After projection the coefficient of one child moment at one node is
    a restricted basis coefficient times the relative patch area. Keep
    errors in the upper part of the tree separate, including input rounding.
    """
    if (
        not 0 <= depth <= 5
        or indices.shape != (2, 15)
        or not np.array_equal(np.unique(indices), np.arange(25))
        or any(len(set(row)) != 15 for row in indices)
    ):
        raise ValueError("invalid projection")
    root, unit = basis()[0]
    total = np.zeros(25, object)
    visited = set()
    parts = []

    def record(error, h, ids):
        if gram and error:
            mapped = np.zeros((15, 25), object)
            mapped[:, ids] = h
            parts.append((error, mapped))

    def collect(node, h, level, local, ids):
        if node is None:
            return 0
        if isinstance(node, int):
            if level != 0 or not 0 <= node < len(answers) or node in visited:
                raise ValueError("inconsistent partition")
            visited.add(node)
            error = answers[node][1]
            if type(error) is not int or error < 0:
                raise ValueError("negative or invalid moment error")
            local += error * abs(h).max(axis=0)
            record(error, h, ids)
            return error
        return sum(
            collect(child, op @ h, level - 1, local, ids)
            for op, child in zip(split(), node[1], strict=True)
        )

    for node, (_, bound, _), ids in zip(roots, result, indices, strict=True):
        local = np.zeros(15, object)
        leaves = collect(node, root, depth, local, ids)
        # Subtract only the unrounded contribution, never an upper-rounded share.
        remaining = bound * 4**depth - leaves
        if remaining < 0:
            raise ValueError("inconsistent root error")
        total[ids] += local + remaining * 16**depth * abs(root).max(axis=0)
        record(remaining, root * 16**depth, ids)
    if len(visited) != len(answers):
        raise ValueError("unmatched patch")

    def paired(square):
        length = isqrt(2 * square)
        return Fraction(
            (length + int(length**2 < 2 * square)) * 200000, 2 * UNIT * unit * 64**depth
        )

    if witness is not None:
        if not gram or depth != 5 or witness != []:
            raise ValueError("expected empty witness for the fine projection")
        witness.append((parts, Fraction(200000, 2 * UNIT * unit * 64**depth)))
    component = paired(total @ total)
    if gram:
        return component, paired(
            gram_square(parts, total, count=None if depth == 5 else 128)
        )
    return component


def both_projections(roots, answers, result, indices, *, witness=None):
    """Reconstruct level four from the same level-five subtree replies."""
    parents = []

    def collapse(node, level):
        if node is None:
            return None
        if isinstance(node, int):
            raise TypeError("missing fifth level")
        if not level:
            parents.append(combine(node, answers))
            return len(parents) - 1
        return node[0], [collapse(child, level - 1) for child in node[1]]

    fine = load_radius(roots, answers, result, 5, indices, gram=True, witness=witness)
    upper = [collapse(root, 4) for root in roots]
    for root, projected in zip(roots, upper, strict=True):
        original = combine(root, answers)
        rebuilt = combine(projected, parents)
        if original[:2] != rebuilt[:2] or not np.array_equal(original[2], rebuilt[2]):
            raise ValueError("inconsistent ancestor sum")
    coarse = load_radius(upper, parents, result, 4, indices, gram=True)
    return coarse, fine


def integrate(
    exe,
    blocks,
    base,
    last,
    *,
    stop=None,
    workers=6,
    depth=4,
    indices=None,
    gram=False,
    compare=False,
    witness=None,
    adaptive=None,
    progress=None,
    coverage=Fraction(2, 3),
    extended=False,
):
    if extended:
        if not 1 <= len(blocks) <= 64:
            raise ValueError("invalid extended history")
        for j in range(0, len(blocks), 32):
            validate(blocks[j : j + 32], base, last)
    else:
        validate(blocks, base, last)
    if witness is not None and not compare:
        raise ValueError("witness requires the fine projection")
    if compare and (depth != 5 or not gram or indices is None):
        raise ValueError("two projections require a depth-five Gram evaluation")
    if not 1 <= workers <= 8 or not 0 <= depth <= min(5, base):
        raise ValueError("invalid partition")
    leaves = []
    roots = [partition([b[i] for b in blocks], depth, leaves) for i in range(2)]

    def run(batch, extra):
        def worker(group):
            if stop is not None and stop.exists():
                raise InterruptedError("stopped before next patch")
            replies = invoke(exe, group, base - depth + extra, last - depth + extra)
            # Only the two original input faces need the input rounding term.
            return [
                (n, e - 3 * len(h), m)
                for h, (n, e, m) in zip(group, replies, strict=True)
            ]

        groups = [batch[j : j + 2] for j in range(0, len(batch), 2)]
        with ThreadPoolExecutor(max_workers=workers) as pool:
            rows = []
            for chunk in pool.map(worker, groups):
                rows.extend(chunk)
                if progress is not None and (
                    len(rows) % 32 == 0 or len(rows) == len(batch)
                ):
                    progress(base + extra, len(batch), rows)
            return rows

    def assemble(answers, proof):
        result = []
        for root in roots:
            visits, bound, total = combine(root, answers)
            result.append((visits, bound + 3 * len(blocks), total))
        if compare:
            return result, both_projections(
                roots, answers, result, indices, witness=proof
            )
        if indices is not None:
            return result, load_radius(
                roots, answers, result, depth, indices, gram=gram
            )
        return result

    if adaptive is not None and (
        not compare or last >= 20 or witness != [] or not callable(adaptive)
    ):
        raise ValueError(
            "selective refinement requires both projections and one extra level"
        )
    answers = run(leaves, 0)
    if adaptive is not None:
        audit = {}
        pilot = []
        rows, bounds = assemble(answers, pilot)
        if adaptive(rows, bounds, pilot, audit) is False:
            witness.extend(pilot)
            return rows, bounds
        answers = substitute(
            answers,
            lambda ids: run([leaves[i] for i in ids], 1),
            audit,
            coverage=coverage,
        )
    return assemble(answers, witness)
