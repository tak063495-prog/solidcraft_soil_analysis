"""Generate an offline decision timeline for all C-02 load stages."""

import argparse
import json

from shift_report import OUT, ROOT, compare, load

PAGE = ROOT / "reclosure.html"
TEMPLATE = ROOT.parent / "reclosure.template.html"
REVERSAL = ROOT / "reversal.html"
ORIGINAL = {
    "TITLE": "開離と再接触後の滑り",
    "LEAD": "開離中に滑りが止まる位置と、再接触後にどの向きへずれるかを考慮し、相対差の上限を絞りました。",
    "METHOD": "従来の上限には、せん断中の固着を考慮した結果も含みます。今回は増分 1,050 から、閉じていた割合と滑りのずれを符号付きで追跡しました。以前の上限と新しい上限の小さい方を使い、分母と判定基準を維持しています。",
    "NAME": "reclosure",
    "EXTRA": "",
    "DISPLAY": "",
    "COLUMNS": "",
}
AXIS = {
    "TITLE": "逆載荷と再載荷の滑り",
    "LEAD": "滑りの向きに近い座標軸で、基準側の滑りが少なくともどれだけあるかを求め直しました。差の上限と 0.1% の判定基準は維持しています。",
    "METHOD": "開離と再接触後の比較で求めた分子はそのまま使います。増分 2,013〜3,542 は基準側の滑りを 32,768 の三角形で調べ、分母の下限を更新しました。CSV 末尾の 4 列は更新前後の滑り場と符号付き面積分の下限で、単位は 2⁻⁴⁰ m です。",
    "NAME": "reversal",
    "EXTRA": '<p id="floor"></p>\n<button id="example">再載荷で符号付き面積分を見る</button>\n',
    "DISPLAY": """ const value=v=>(v*1e6/2**40).toFixed(3)+" µm";
 $("floor").textContent="基準側の下限　"+value(row[key+4])+" → "+value(row[key+6]);
 $("example").onclick=()=>{$("metric").value="1";refresh();select(3200)};
""",
    "COLUMNS": ",prior_field_floor,prior_signed_floor,field_floor,signed_floor",
}


def render(*, reversal=False):
    if reversal:
        import axis_report

        report, series = axis_report.compare()
        output, parts = axis_report.OUT, AXIS
    else:
        report, series = compare()
        output, parts = OUT, ORIGINAL
    if report != load(output):
        raise ValueError("reclosure comparison changed")
    text = TEMPLATE.read_text(encoding="utf8")
    for k, v in parts.items():
        token = f"@@{k}@@"
        if text.count(token) != (2 if k == "TITLE" else 1):
            raise ValueError("invalid template token")
        text = text.replace(token, v)
    body = json.dumps(series, allow_nan=False, separators=(",", ":"))
    if "<" in body or text.count("@@STEPS@@") != 1:
        raise ValueError("wrong template data")
    return text.replace("@@STEPS@@", body).encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--reversal", action="store_true")
    args = cli.parse_args()
    path = REVERSAL if args.reversal else PAGE
    body = render(reversal=args.reversal)
    if args.check:
        if path.read_bytes() != body:
            raise ValueError("different decision timeline")
    else:
        with path.open("xb") as f:
            f.write(body)
