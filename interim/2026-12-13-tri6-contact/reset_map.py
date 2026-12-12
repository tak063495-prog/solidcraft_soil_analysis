"""Draw the resolved and unresolved Tri6 regions and check interior samples."""

import argparse
from pathlib import Path

import numpy as np
from reset_area import HERE, classify, inputs, load, require, subdivide
from tri6_history import material
from water import setting

LABELS = {
    "legacy-4": "既定 Duffy Q4",
    "symmetric-4": "対称 Q4",
    "duffy-12": "Duffy Q12",
    "symmetric-12": "対称 Q12",
}


def mesh():
    path = setting("affine", "legacy-4")[0]
    nodes = np.asarray(load(path)["nodes"])[:, :2]
    field = load(HERE / "water.json")["affine"]
    sides = field["boundary"]["sides"]
    # The whole experiment consists of the two halves of one unit square.
    require(
        np.array_equal(nodes[sides[0][0][:3]], [[0, 1], [0, 0], [1, 1]])
        and np.array_equal(nodes[sides[1][0][:3]], [[0, 0], [1, 0], [1, 1]]),
        "unexpected geometry",
    )
    return nodes, sides, field["samples"]


def direct(points, u, nodes, sides):
    """Pointwise Coulomb update using the original substeps and both Tri6s."""
    slip = np.zeros(len(points), dtype=bool)
    first = points[:, 1] >= points[:, 0]
    for ids, (a, b) in zip((first, ~first), sides, strict=True):
        if not np.any(ids):
            continue
        m = nodes[a[:3]]
        l = np.column_stack((points[ids], np.ones(ids.sum()))) @ np.linalg.inv(
            np.column_stack((m, np.ones(3)))
        )
        require(l.min() >= -1e-14, "outside triangle")
        shape = np.column_stack((l * (2 * l - 1), 4 * l * np.roll(l, -1, axis=1)))
        jumps = shape @ (u[:, b] - u[:, a])
        traction = np.zeros((len(l), 2))
        for i, n in enumerate((4, 4, 1, 1, 1, 1, 1, 1)):
            q, _, status = material(
                jumps[i], jumps[i + 1], traction, np.full(len(l), n)
            )
            traction = q[:, :2]
        slip[ids] = status == 2
    return slip


def partition(u, nodes, sides, depth):
    """Retain triangles in world coordinates. Check the decisions on a separate path."""
    triangles = np.array([nodes[a[:3]] for a, _ in sides])
    data = inputs(u, sides)
    inside = []
    for level in range(depth + 1):
        if level:
            a, b, c = triangles.transpose(1, 0, 2)
            p, q, r = (a + b) / 2, (b + c) / 2, (c + a) / 2
            triangles = (
                np.array([[a, p, r], [p, b, q], [r, q, c], [p, q, r]])
                .transpose(2, 0, 1, 3)
                .reshape(-1, 3, 2)
            )
            data = subdivide(data)
        slip, stick = classify(data)
        resolved = slip | stick
        if resolved.any():
            centers = triangles[resolved].mean(axis=1)
            np.testing.assert_array_equal(
                direct(centers, u, nodes, sides), slip[resolved]
            )
        inside.extend(triangles[slip])
        triangles = triangles[~resolved]
        data = data[~resolved]
    return np.array(inside), triangles


def panel(x, y, key, row, nodes, sides, samples, depth):
    def pair(p):
        return f"{(p[0] - 0.25) * 660:.2f},{(0.75 - p[1]) * 660:.2f}"

    def path(cells):
        return "".join("M" + " ".join(pair(p) for p in cell) + "Z" for cell in cells)

    u = np.asarray(row["u"])
    solid, maybe = partition(u, nodes, sides, depth)
    bounds = row["bounds"][depth]
    require(len(maybe) == bounds["undecided"], "boundary count")
    corners = solid[:, 1:] - solid[:, :1]
    area = (
        np.abs(
            corners[:, 0, 0] * corners[:, 1, 1] - corners[:, 0, 1] * corners[:, 1, 0]
        ).sum()
        / 2
    )
    require(area == bounds["lower_m2"], "polygon area")
    selected = set(row["sliding_indices"])
    pts = np.asarray(samples)[:, :2]
    np.testing.assert_array_equal(
        np.flatnonzero(direct(pts, u, nodes, sides)), row["sliding_indices"]
    )
    require(
        np.all((solid > 0.25) & (solid < 0.75))
        and np.all((maybe > 0.25) & (maybe < 0.75)),
        "clipped map",
    )
    dots = []
    for i, p in enumerate(pts):
        if min(p) < 0.25 or max(p) > 0.75:
            continue
        cx, cy = pair(p).split(",")
        status, color, r = (
            ("滑り", "#ad3215", 4.2) if i in selected else ("固着", "#203247", 2.8)
        )
        dots.append(
            f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="{color}" stroke="white" stroke-width="1"><title>#{i} {status}  ({p[0]:.4f}, {p[1]:.4f}) m</title></circle>'
        )
    lo = row["bounds"][-1]["lower_m2"] * 100
    hi = row["bounds"][-1]["upper_m2"] * 100
    # Round the displayed area percentage bounds outwards.
    lo = int(lo * 1000) / 1000
    hi = (int(hi * 1000) + 1) / 1000
    return f"""<g transform="translate({x},{y})">
    <text class="name" x="0" y="0">{LABELS[key]}</text>
    <text x="0" y="29" class="sub">{len(pts)} 点中 {len(selected)} 点で滑り</text>
    <g transform="translate(0,53)">
      <rect width="330" height="330" fill="#eef3f6"/>
      <path d="M165 0V330 M0 165H330" stroke="#c2d2de" stroke-dasharray="3 5" fill="none"/>
      <path d="{path(maybe)}" fill="#f3be65" stroke="#f3be65" stroke-width=".35"/>
      <path d="{path(solid)}" fill="#39ad9e" stroke="#39ad9e" stroke-width=".35"/>
      <path d="M0 330 L330 0" stroke="#2f535f" stroke-dasharray="5 6" fill="none" opacity=".55"/>
      {"".join(dots)}
      <text x="6" y="20" class="axis">0.75</text>
      <text x="6" y="321" class="axis">0.25</text>
      <text x="321" y="321" text-anchor="end" class="axis">0.75</text>
    </g>
    <text class="sub" x="0" y="417">積分点の重みから</text>
    <text class="value" x="330" y="417" text-anchor="end">{row["native_area_m2"] * 100:.3f}%</text>
    <text class="sub" x="0" y="448">変位場から</text>
    <text class="value" x="330" y="448" text-anchor="end">{lo:.3f} ～ {hi:.3f}%</text>
    </g>"""


def render(depth=9):
    nodes, sides, samples = mesh()
    data = load(HERE / "reset_area.json")
    views = []
    for i, key in enumerate(LABELS):
        row = data["cases"]["combined-" + key]
        views.append(
            panel(40 + 364 * i, 197, key, row, nodes, sides, samples[key], depth)
        )
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1502 754" width="1502" height="754" role="img" aria-labelledby="title description" lang="ja">
<title id="title">静水圧への切替え後に残る滑り領域</title>
<desc id="description">4種類の求積の全てで対角線の中央付近に滑り領域がある。Q4ではそこに積分点がない。Q12では積分点の重みの和が変位場からの上界を上回る。</desc>
<style>text{{fill:#183747;font:19px 'Yu Gothic UI',sans-serif}} .name,.value{{font-weight:700}}.name{{font-size:24px}}.title{{font-size:34px;font-weight:700}}.sub{{fill:#466070}}.axis{{font-size:14px;fill:#607788}}.foot{{font-size:17px}}</style>
<rect width="1502" height="754" fill="white"/>
<text id="headline" class="title" x="40" y="61">静水圧への切替え後に残る滑り領域</text>
<text class="sub" x="40" y="103">接触面の中央 0.5 m 四方を拡大。左下が (0.25, 0.25) m、斜めの破線は2枚の三角形の境界です。</text>
<g transform="translate(40,136)">
<rect width="19" height="15" y="-10" fill="#39ad9e"/><text x="28" y="5">滑り領域</text>
<rect width="19" height="15" x="166" y="-10" fill="#f3be65"/><text x="194" y="5">判定保留</text>
<circle cx="340" cy="-3" r="5" fill="#203247"/><text x="355" y="5">固着点</text>
<circle cx="482" cy="-3" r="6" fill="#ad3215"/><text x="497" y="5">滑り点</text>
</g>
{"".join(views)}
<path d="M40 672 H1462" stroke="#c2d2de"/>
<text class="foot" x="40" y="704">割合は接触面全体（1 m²）に対する値です。各条件で受理した変位経路を固定し、二次補間した面上で摩擦則を再計算しました。</text>
<text class="foot sub" x="40" y="732">図の領域は {depth} 段、数値の上下界は 16 段の三角形細分によるものです。地盤や変位の離散化誤差は含みません。</text>
</svg>"""


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    with args.output.open("x", encoding="utf-8", newline="\n") as f:
        print(render(), file=f)
