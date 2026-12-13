# C-01 全工程の間隙比を節点変位から照合する

**N1,024 の元経路で、保存した間隙比と節点変位から求めた間隙比の最大絶対差は 6.845×10⁻¹³ から 1.111×10⁻¹⁶ 未満に減った。** この比較では、全試行と間隙比を除く 21 場のデータを同一にした。差はいずれも微小で、物理的な予測精度を表す値ではない。

## 比較方法

[初期釣合いの検査](REFERENCE_VOLUME.ja.md)を全工程に拡張した。[計算コード](volume_path.py)は、元のメッシュと材料から各要素のひずみ・変位行列を別に組み立てる。初期釣合い中の変位も含む節点変位を掛け、伸びを正とした 3 つの垂直ひずみを足す。求めた体積ひずみを εᵥ とすると、間隙比は次式になる。

```text
e = e₀ + (1 + e₀) expm1(εᵥ)
```

初期係数と初期変位は 0、初期間隙比は両側とも 0.7。湿潤柱の 12 要素、各 27 積分点、7 工程、各 256 座標で検査した。3 水準の合計は 1,741,824 成分。接触面での滑りは含むが、土の塑性ひずみは 0 の経路である。保存したひずみからも別に間隙比を再構成し、どちらの結果も残した。

## 接触履歴が同一の条件

[全水準の数値](volume-matched.json)。元の入力、棄却を含む試行履歴、受理時の塑性散逸、独立に再構成した力、間隙比以外の 21 場がすべて一致することを検査した。表は節点変位からの再構成との差の最大値。0.7 付近の倍精度浮動小数点の隣接値の間隔を 1 とした。0 は一致を表す。

|更新方法と水準|初期釣合い|せん断|開離|再接触|反転|再載荷|復帰|
|---|---:|---:|---:|---:|---:|---:|---:|
|増分ごと N256|852|1,386|1,402|1,429|1,456|1,736|1,738|
|増分ごと N512|1,782|2,647|2,729|2,728|2,748|3,732|3,774|
|増分ごと N1,024|3,454|5,439|5,381|5,345|5,360|6,118|6,165|
|初期体積基準、各水準|1|1|1|1|1|1|1|

増分ごとの更新では、最も細かい N1,024 でも初期釣合いの後に差が拡大した。初期体積を基準にするとどの工程でも最大 1 間隔に収まった。全工程での最大絶対差は N256 で 1.930×10⁻¹³、N512 で 4.190×10⁻¹³、N1,024 で 6.845×10⁻¹³ から、いずれも 1.111×10⁻¹⁶ 未満となった。

## 再載荷の局所分割を増やした条件

[元経路](volume-path-original.json)と[別経路](volume-path-alternate.json)でも、全工程、全水準で最大 1 間隔以内だった。節点変位から再構成した 6 ひずみ成分と保存値の差はどちらも最大 7.990×10⁻¹⁷ 未満。ここでの差は整合性の点検に用い、[工程ごとの元の精度判定](RELOAD_PAIR.ja.md)は変更しない。

## 開離量を 80% にした場合

[工程別設定の 3 水準](volume-path-reduced.json)でも 1,741,824 成分を照合した。節点変位から計算し直した値と違ったのは 18,271 成分で、差はすべて隣接値 1 間隔。保存ひずみから計算し直した場合も最大 1 間隔だった。[再接触の反力の未達](BOUNDARY_OPTIONS.ja.md)はこの検査とは分けて扱う。

[再接触でも局所分割を増やした条件 D](volume-path-recontact.json)では同じ 1,741,824 成分中、節点変位から再構成した間隙比と異なるのは 18,223 成分、保存ひずみからでは 19,216 成分だった。差は全て 1 間隔だった。[後続 3 工程の累積塑性散逸](RECONTACT_FLOOR.ja.md)は未達のまま。

[開離と再接触の両方を細分した条件 E](volume-path-paired.json)では節点変位からの再構成で 18,275 成分、保存ひずみからの再構成で 19,218 成分が異なり、差は最大 1 間隔だった。[開離中の終点仕事](PAIRED_FLOOR.ja.md)の判定は未達。

## 再現手順

比較には保存済みの全履歴が必要。新しい解析は実行しない。リポジトリ内の記録だけを検査するには最後の行を使う。

```powershell
$d = 'interim/2026-12-13-c01-substeps'
$base = 'runs/water/c01-current'
$ref = 'runs/water/weekly/c01-reference-volume'
$reload = 'runs/water/weekly/c01-reload'
python "$d/volume_path.py" $base matched runs/volume-match.json --reference $ref
python "$d/volume_path.py" $reload original runs/volume-original.json
python "$d/volume_path.py" $reload alternate runs/volume-alternate.json
python "$d/volume_path.py" runs/water/weekly/c01-select reduced runs/volume-reduced.json
python "$d/volume_path.py" runs/water/weekly/c01-select recontact runs/volume-recontact.json
python "$d/volume_path.py" runs/water/weekly/c01-select paired runs/volume-paired.json
python "$d/volume_path.py" runs/water/weekly/c01-select loading runs/volume-path-loading.json
python "$d/volume_path.py" runs/water/weekly/c01-select closing runs/volume-path-closing.json
python -m unittest discover -s $d -p test_volume_path.py
```
