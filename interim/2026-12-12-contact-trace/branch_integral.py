"""Partition the exact P4 history integral. Recombine in original tree order."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
from normal_rational import split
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


def integrate(exe, blocks, base, last, *, stop=None, workers=6, depth=4):
    validate(blocks, base, last)
    if not 1 <= workers <= 8 or not 0 <= depth <= min(5, base):
        raise ValueError("invalid partition")
    leaves = []
    roots = [partition([b[i] for b in blocks], depth, leaves) for i in range(2)]

    def worker(group):
        if stop is not None and stop.exists():
            raise InterruptedError("stopped before next patch")
        replies = invoke(exe, group, base - depth, last - depth)
        # Only the two original input faces need the input rounding term.
        return [
            (n, e - 3 * len(h), m) for h, (n, e, m) in zip(group, replies, strict=True)
        ]

    groups = [leaves[j : j + 2] for j in range(0, len(leaves), 2)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        answers = [item for chunk in pool.map(worker, groups) for item in chunk]
    result = []
    for root in roots:
        visits, bound, total = combine(root, answers)
        result.append((visits, bound + 3 * len(blocks), total))
    return result
