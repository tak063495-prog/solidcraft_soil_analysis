# 断面の数値と操作の検査

[画面の読み方](../../docs/STAGE_SECTION.ja.md) ・ [斜面](../../docs/stage-section-slope.html) ・ [部分再設置](../../docs/stage-section-rebirth.html)

## 確認した範囲

- [断面表示用の数値](../../tools/export_stage_section.py) は、元の結果から [SolidCraft 用のフレーム抽出器](../../tools/export_solidcraft_view.py) を用いて作った。CAD や SolidCraft 本体を起動せず、通常の施工解析 JSON を使う。
- [照合器](verify.py) は表示用の抽出器を使わずに元の有効応力・間隙比と積分重みから要素平均を計算し直す。全変位・表示変位・増分を有効な全節点で元の値と照合し、無効部分は空欄を要求する。各表示ファイルの結果 SHA-256、メッシュ識別子、求解時のソルバー識別子を突き合わせる。

|資料|工程数|有効な要素の延べ数|非表示の要素の延べ数|有効な節点の延べ数|積分点の延べ数|要素平均の最大絶対差*|
|---|---:|---:|---:|---:|---:|---:|
|斜面 xy1-ny1|2|2,400|0|5,166|64,800|1.14×10⁻¹³ 以下|
|接触面の部分再設置|5|114|6|387|3,078|8.53×10⁻¹⁴ 以下|

*平均有効応力・鉛直有効応力は kPa、間隙比は無次元。いずれも同じ絶対差の上限で検査した。節点変位は mm に換算後に一致した。斜面解析自体の [5% 判定は未達](../2026-12-12-griffiths-levels/README.ja.md)。

## ブラウザー検査

ネットワークを無効にした Edge で [検査コード](browser_check.py) を実行した。画面で使う四面体の交差多角形と同じ計算で、斜面の 3 断面（Y = 0、0.5、1 m）にある各 661 点の X・Z 変位を読み出した。面積はいずれも 220 m²。計 1,983 点で[保管済みの変位](../2026-12-12-griffiths-levels/xy1-ny1/samples.json.gz)との差は最大 1.25×10⁻¹⁴ mm 以下だった。これは同じ 3D 解析の表示の照合である。

Tet4 の 1 次式と Tet10 の混合項を含む 2 次式を使って、3 方向計 270 点で成分とベクトル長を照合した。最大差は 5.33×10⁻¹⁵ 以下だった。部分再設置の 13 量、320〜1,440 px の 7 幅、掘削前後の面積、座標指定、工程切替、配色の固定、同一平面の正負、無効部分、5 工程の CSV を検査した。

## 再現

既存の Python 検証環境でリポジトリ直下から実行する。ブラウザー検査には別途 Playwright と Edge を使う。表示するだけなら不要。

```powershell
$d = 'interim/2026-12-13-stage-sections'
$edge = 'C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe'
python -m unittest discover -s tools -p 'test_stage_section.py'
python "$d/browser_check.py" docs/stage-section-slope.html docs/stage-section-rebirth.html --browser $edge
& "$d/verify_cli.ps1" -OutputDirectory 'runs/section cli' -PythonPath (Get-Command python.exe).Source
```

手元の完走した Tet10 の `$result` と、そこから作成した `$page` があれば、次のコマンドで元の全工程を照合できる。別の実行時に生成した HTML では結果のハッシュが異なるため、対応する組を指定する。

```powershell
python "$d/verify.py" $result $page
```
