# 地盤積分点の応力経路の照合

[操作と制限](../../docs/STAGE_STRESS.ja.md) ・ [静水圧への復帰](../../docs/stage-stress-water.html) ・ [上層掘削](../../docs/stage-stress-excavation.html) ・ [数値とハッシュ](checked.json)

## 検査した値

2026 年 12 月 13 日、同梱の 3 例と SolidCraft からの 3 例の確定状態を使用した。計 37 工程、毎工程で有効だった点を延べ 24,232 件検査した。上層掘削後に無効な 124 件の数値は空欄のまま維持した。

|計算|点数|工程|有効な点と工程の組|無効|
|---|---:|---:|---:|---:|
|Column|12|3|36|0|
|WetCycle|324|7|2,268|0|
|SeepageReset|324|9|2,916|0|
|CAD 掘削|248|4|868|124|
|CAD 乾燥接触|1,296|7|9,072|0|
|CAD 湿潤接触|1,296|7|9,072|0|

掘削の上層だけを指定した追加出力は同一解の再集計で、上表には重ねて数えていない。372 件が有効、124 件が無効だった。

- 出力では元のレビューのハッシュと確定状態、VTU の点番号、位置、体積重み、要素、材料、応力、間隙比、間隙水圧、全応力を照合する。旧形式 `/1` は 1 点の Tet4 のセル出力だけなので、点別水圧と全応力は入力の水位と応力から計算する。材料番号をセルにだけ持つ `/4` では所有要素を介して照合する。
- [再計算](verify.py)では偏差テンソルのフロベニウスノルムから q を求めた。対称な応力テンソルの対角に十分大きな定数を加えて正定値にし、特異値分解の後に同じ定数を引いて主応力を確認した。基準は最大絶対差 2×10⁻¹⁰ kPa 以内。6 例の最大差は q が 8.527×10⁻¹⁴ kPa 未満、有効主応力は 3.681×10⁻¹² kPa 未満だった。
- SeepageReset では、地盤内の全水頭の解析式は 2 + 0.16x − 0.10y + z m。鉛直の単位勾配と入力の透水係数行列の組で側面流束がゼロになる。全水頭から積分点の標高を引いた圧力水頭に単位体積重量 10 kN/m³ を掛け、流れの工程から静水圧へ戻す直前までの 2,268 点を照合した。水圧と全応力の最大差はともに 1.100×10⁻¹¹ kPa 未満。これは当該入力の線形な水頭場に関する検査である。
- [不整合検査](verify_mismatch.py)では位置、重み、有効応力、間隙比、材料、水圧、有効要素の改変をすべて検出した。出力済みの表、画面、記録の 3 種類の変更も検出し、復元後に再検査が成功した。
- オフラインの Edge で幅 375 と 1,280 px を使用した。応力経路の点がほぼ重なる場合に選択が変わる不具合を修正し、手前に描いた点を優先するようにした。上層だけの追加出力を含めて 119 件の工程・領域の組み合わせで最大 q の点と表の値、または無効表示を検査した。ブラウザーで保存した 7 個の CSV の全 24,852 行を元の出力と照合した。
- プロットは施工の工程末を比較する。数値照合ではモデルの妥当性、空間収束、連続解の精度は判定しない。

## 再現

[CAD からの実行](../2026-12-13-cad-workflow/README.ja.md)の 3 解析のレビューを `runs/cad/excavation`、`runs/cad/dry`、`runs/cad/wet` に用意する。接触ジョブは `analysis` 以下が対象。[同梱の 3 例](../../docs/STAGE_EXAMPLES.ja.md)を `runs/examples` 以下に例の名前で出力する。

```powershell
$d = 'interim/2026-12-13-stage-stress'
$python = '.\.venv\Scripts\python.exe'
$out = 'runs/stress-check'
& $python -m unittest discover -s $d
foreach ($name in 'Column','WetCycle','SeepageReset','excavation','wet','dry') {
  $src = if ($name -in 'Column','WetCycle','SeepageReset') { 'runs/examples' } else { 'runs/cad' }
  & $python scripts/stage_stress.py "$src/$name" "$out/$name"
  & $python scripts/stage_stress.py "$src/$name" "$out/$name" --check
}
& $python scripts/stage_stress.py runs/cad/excavation "$out/layer" --region 2
& $python scripts/stage_stress.py runs/cad/excavation "$out/layer" --check
& $python "$d/verify.py" runs/cad runs/examples $out
& $python "$d/verify_mismatch.py" runs/examples/SeepageReset $out
```

画面の自動検査には Playwright が読み込める Python と Edge を使う。PowerShell の実行経路を確認するには、ビルド済みのソルバーと CAD 環境で次の 2 番目のコマンドを使う。新しい作業先で浸透流の同梱例と MCC の接触面モデルを計算する。

```powershell
& $python "$d/browser_check.py" $out --browser 'C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe' --screens "$out/screens"
& "$d/verify_cli.ps1" -OutputDirectory 'runs/stress-command'
```

## PowerShell からの実行結果

`-StageStress` と `-PrepareOnly` または `-StageReview:$false` の組み合わせは出力フォルダー作成前に拒否した。通常の `Invoke-Stages.ps1 -Example SeepageReset -StageStress` は 9 工程、32 受理、3 棄却で完走し、直接呼び出したときと 2,916 行の CSV がバイト単位で一致した。

`Invoke-Joints.ps1 -Mcc -StageStress -JointReview` では SolidCraft から 2 ボディを取得し、分離後の 126 節点・48 要素・土の積分点 1,296 点を使って計算した。7 工程、25 受理、3 棄却。材料の定義は入力の `mcc` による。先行圧密圧力の最大値は 200 kPa から 220.451 kPa に変化した。[追加照合](mcc-checked.json)では 9,072 件すべてで最大絶対差が 3.695×10⁻¹³ kPa 未満だった。これを含め、重複出力を除いた実解析は計 7 件、44 工程、33,304 件の有効な点と工程の組となった。
