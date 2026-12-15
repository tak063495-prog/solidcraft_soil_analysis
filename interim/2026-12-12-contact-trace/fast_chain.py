"""Specialize the pinned angular integrator without changing the quadrature."""

import hashlib
import math
from pathlib import Path

from normal_rational import POWERS, split
from slip_chain import compile_program, program

REFERENCE = "07cd14523527420cf467f3410b499367f7f36db0c3ad4c51e21a3fc9f56a5692"
EXECUTOR = "89084458fcbe43f5981d66f7ce87a4821d603d4b09392684ff7863787110d475"
HELPERS = Path(__file__).with_name("verified_root.rs.inc")


def product(row):
    return " + ".join(f"v[{i}]*{w}" for i, w in enumerate(row) if w) or "0"


def matrix_function(name, *, transpose=False):
    lines = [f"fn {name}(v:V,k:usize)->V {{ match k {{"]
    for k, op in enumerate(split()):
        lines.append(f"{k} => [")
        for row in op.T if transpose else op:
            expression = product(row)
            lines.append(f"{expression}," if transpose else f"({expression}) >> 4,")
        lines.append("],")
    lines.append("_ => unreachable!(),}}")
    return "\n".join(lines)


def mass_function():
    # Common factor (4!)² cancels exactly, including for negative numerators.
    lines = ["fn mass_fast(v:&V)->V { ["]
    for a in POWERS:
        weights = [
            math.prod(math.comb(x + y, x) for x, y in zip(a, b, strict=True))
            for b in POWERS
        ]
        lines.append(f"({product(weights)}) / 3150,")
    lines.append("]}")
    return "\n".join(lines)


def specialize(original):
    if hashlib.sha256(original).hexdigest() != REFERENCE:
        raise ValueError("different angular source")
    text = original.decode()
    for old, new in (
        ("let r = rules();", "let r = rules();\n    check_rules(&r);"),
        ("for op in &r.children {", "for cell in 0..4 {"),
        ("restrict(v, op)", "restrict_fast(v, cell)"),
        (
            "for &(i, j, w) in op {\n                dst[j] += w * src[i];",
            "for (a,b) in dst.iter_mut().zip(transpose_fast(src,cell)) {\n                *a += b;",
        ),
        (
            "fn leaf(history: &[Input], r: &Rules,",
            "fn leaf(history: &[Input], _r: &Rules,",
        ),
        ("slip.map(|v| full(&v, r))", "slip.map(|v| mass_fast(&v))"),
        ("square[i].isqrt()", "verified_root(square[i])"),
        ("(a * a + b * b).isqrt()", "verified_root(a*a+b*b)"),
        ("lo = lo.min(dot / (d + 1));", "lo = lo.min(dot);"),
        ("hi = hi.max(up(dot, d));", "hi = hi.max(dot);"),
        (
            "let turn = edge_width",
            "let lo = lo / (d+1);\n    let hi = up(hi, d);\n    let turn = edge_width",
        ),
    ):
        if text.count(old) != 1:
            raise ValueError("unexpected angular expression: " + old)
        text = text.replace(old, new)
    return "\n".join(
        (
            text,
            HELPERS.read_text(encoding="utf8"),
            matrix_function("restrict_fast"),
            matrix_function("transpose_fast", transpose=True),
            mass_function(),
            "",
        )
    ).encode()


def code():
    return specialize(program(angular=True))


def build_fast(folder):
    data = code()
    if hashlib.sha256(data).hexdigest() != EXECUTOR:
        raise ValueError("different specialized kernel")
    return compile_program(folder, data)
