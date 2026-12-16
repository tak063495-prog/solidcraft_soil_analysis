"""Compile the extended interval integrator without modifying the archived executable."""

import hashlib
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TRACE = HERE.parent / "2026-12-12-contact-trace"
sys.path.insert(0, str(TRACE))
import fast_chain
from normal_rational import POWERS
from slip_chain import compile_program


def tables():
    basis = list(map(tuple, POWERS))
    if basis != [(i, j, 4 - i - j) for i in range(5) for j in range(5 - i)]:
        raise ValueError("unexpected basis")
    a = np.array(
        [
            [
                math.comb(4, x)
                * math.comb(4 - x, y)
                * int(i) ** x
                * int(j) ** y
                * int(k) ** z
                for x, y, z in basis
            ]
            for i, j, k in basis
        ],
        dtype=np.int64,
    )
    inverse = np.rint(np.linalg.inv(a / 256) * 36).astype(np.int64)
    np.testing.assert_array_equal(a @ inverse, np.eye(15, dtype=np.int64) * 36 * 256)
    sums = [0] * 45
    pairs = []
    for i, lhs in enumerate(basis):
        for j, rhs in enumerate(basis[: i + 1]):
            x, y, z = [a + b for a, b in zip(lhs, rhs, strict=True)]
            k = 9 * x - x * (x - 1) // 2 + y
            w = math.prod(
                math.comb(n, t) for n, t in zip((x, y, z), lhs, strict=True)
            ) * (1 if i == j else 2)
            sums[k] += w
            pairs.append((i, j, int(k), w))
    if sums != [70] * 45:
        raise ValueError("wrong product weights")
    return f"const EVAL:[[i128;15];15]={a.tolist()};\nconst INTERP:[[i128;15];15]={inverse.tolist()};\nconst PAIRS:[(usize,usize,usize,i128);120]={pairs};\n"


def code(cap=1200, skip=6, limit=0):
    orig = fast_chain.code()
    if hashlib.sha256(orig).hexdigest() != fast_chain.EXECUTOR:
        raise ValueError("changed original")
    text = orig.decode()
    here = "    if level >= base {"
    guard = "(1..=32).contains(&count)"
    if text.count(here) != 1 or text.count(guard) != 1:
        raise ValueError("unexpected kernel")
    text = text.replace(guard, "(1..=64).contains(&count)")
    if cap == 0:
        return text.encode()
    text = text.replace(
        here,
        f"""    if level+{skip} >= base && level <= base+{limit} {{
        if let Some(answer)=smooth(tail) {{return answer;}}
    }}
"""
        + here,
    )
    return (
        text
        + f"\nconst ERROR_CAP:i128={cap};\n"
        + tables()
        + (HERE / "smooth.rs.inc").read_text(encoding="utf8").replace("\r\n", "\n")
    ).encode()


EXECUTOR = "72bd63323891da9be0c0d73442bc0179fd5a15c2aa0d260acf82c863e3262920"


def build(folder):
    data = code()
    if hashlib.sha256(data).hexdigest() != EXECUTOR:
        raise ValueError("different quartic certificate")
    return compile_program(folder, data)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    folder.mkdir()
    print(compile_program(folder, code(*map(int, sys.argv[2:]))))
