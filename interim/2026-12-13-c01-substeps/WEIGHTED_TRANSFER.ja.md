# C-01　滑りを重くした幅の提案を別の経路に適用する試験

[反力差と塑性散逸の増分を同じ区間で見る](work-view.html)　[4 経路の分解と再検査](WORK_ORIGINS.ja.md)

2026 年 12 月 13 日 17:40 JST に以下の試験を設定した。[元の経路の試験](WEIGHTED_STEP.ja.md)と全く同じ計測用ビルドを使い、係数、判定値、試行上限、初期状態と基本刻みを変えず、ほかの 3 経路でも反力の差を小さくできるかを調べる。公開ソルバーの既定動作には変更を加えない。

| 経路 | 開離量の倍率 | 反転 | 再載荷 | 元の履歴から次の幅だけを短くできる回数（N256 / N512 / N1024） |
| --- | ---: | ---: | ---: | ---: |
| opening-90 | 0.9 | −0.1 | +0.1 | 20 / 11 / 5 |
| opening-80 | 0.8 | −0.1 | +0.1 | 22 / 12 / 4 |
| alternate | 1.0 | −0.075 | +0.06 | 21 / 13 / 1 |

元の履歴の各受理点で、直後の 1 試行だけを変えると仮定して数えた。実際には後続の試行も解き直す。alternate は元の開離量 100% と再接触終了まで共通なので、その部分は独立な改善例の数に含めず、一致の検査に使う。反転以降の履歴は比較の対象に含める。

- 各経路の従来の入力、参照元と計測用ビルドを SHA-256 で検査する。元の履歴と変更後の履歴で再接触の手前までの全試行、全成分を照合し、再接触中には受理点から次の試行の目標値を復元する。接触状態の差分数も記録する。
- 各経路ごとに全工程 22 項目と工程別 154 項目を同じ基準で評価する。停止や未達があればそのまま記録する。反力は再接触中の 256 標本と全工程の 1,792 標本の両方で、連続する解像度間の差の 2 ノルムとその方向の余弦を比較する。解像度間の一致は厳密解に対する誤差を保証しない。

## 再計算

`$d` はこのディレクトリ、`$w` は 12 条件の従来の計測結果、`$y` は [開離量 100% の試験](WEIGHTED_STEP.ja.md)で作成した滑りを重くした別ビルドと結果の保存先を指す。追加のビルドは不要。既存結果への上書きは行わない。協調停止には `$y/stop` を作成する。

```powershell
foreach ($route in "opening-90", "opening-80", "alternate") {
  foreach ($n in 256, 512, 1024) {
    if (Test-Path "$y/stop") { return }
    python "$d/closed_step.py" $w $y --weighted --route $route --level $n
    if ($LASTEXITCODE) { throw "solve $route $n" }
  }
  python "$d/closed_audit.py" $w $y "$y/$route-report.json" --weighted --route $route
  if ($LASTEXITCODE) { throw "audit $route" }
  python "$d/closed_audit.py" $w $y "$y/$route-report.json" --weighted --route $route --check
  if ($LASTEXITCODE) { throw "check $route" }
}
```

## 工程別の比較

比較プログラムは検査済みの報告から経路名を取り出し、従来の報告、両方の入力と試験ビルドを照合してから同じ経路を比較する。各出力は `--check` で再検査できる。例えば開離量 90% の結果を次のように調べる。

```powershell
$route = "opening-90"
$ref = "$d/opening-90.json" # opening-80 は mid-reclosure.json、alternate は fixed-transfer-alternate.json
$r = "$y/$route-report.json"
python "$d/closed_comparison.py" $w $y --capped $r --output "$y/$route-comparison.json"
python "$d/step_memory.py" $w $y "$y/$route-carry.json" --report $r
python "$d/stage_table.py" $ref $r "$y/$route.csv"
```

## 開離量 90% の結果

[全項目](weighted-opening-90-report.json)　[反力の差](weighted-opening-90-comparison.json)　[累積塑性散逸](weighted-opening-90-carry.json)　[工程別の比較表](weighted-opening-90.csv)

従来と変更後とも全体 22 / 22、工程別 154 / 154 が元の判定を満たした。再接触時の反力差は粗い側で 7.8030 → 5.6306 mN（27.84% 減）、細かい側で 7.1454 → 4.3515 mN（39.10% 減）。観測次数は 0.127 → 0.372、差の方向の余弦は 0.98907 → 0.98891 だった。全工程を通した細かい側の反力差は 71.538 → 70.233 mN で、減少率は 1.82% だった。

再接触の細かい側で差が増えたのは累積塑性散逸だけで、0.209% 増えた。全工程の同じ量の差は 3.23% 減った。全 3 水準で再接触中の共通標本の接触状態は従来と一致した。実際に提案幅を短くしたのは順に 33、16、5 回で、試行数の増減は +12、+9、−6 回、合計 15 回増だった。

## 開離量 80% の結果

[全項目](weighted-opening-80-report.json)　[反力の差](weighted-opening-80-comparison.json)　[累積塑性散逸](weighted-opening-80-carry.json)　[工程別の比較表](weighted-opening-80.csv)

変更前後とも全体 22 / 22、工程別 154 / 154 が基準を満たした。再接触の反力差は粗い側で 8.6907 → 5.8480 mN（32.71% 減）、細かい側で 7.4472 → 5.0541 mN（32.13% 減）。両方の差は小さくなったが、観測次数は 0.223 → 0.210 に低下した。方向の余弦は 0.98821 → 0.98467。全工程での細かい側の反力差は 71.440 → 70.401 mN（1.45% 減）だった。

再接触で細かい側の差が増えたのは累積塑性散逸のみで、増加率は 0.203%。全工程では同じ量の差が 1.58% 減った。再接触中の共通標本で接触状態が変わった点はなかった。短くした提案は 33、14、4 回で、試行数の増減は +10、+5、−4 回、合計 11 回増だった。

## 共通の 4 工程の照合

開離量 100% の元経路と alternate の同一水準で、初期釣合い、せん断、開離、再接触が同じかを照合する。すべての試行を行単位で比較し、共通座標 1,024 点の全 22 項目を照合する。経路を取り違えていないことを確かめるため、反転時の変位に差が出ることも検査する。

```powershell
python "$d/weighted_prefix.py" $w $y "$y/alternate-report.json" "$y/alternate-prefix.json"
python "$d/weighted_prefix.py" $w $y "$y/alternate-report.json" "$y/alternate-prefix.json" --check
```

全 3 水準が揃う前にも `closed_audit.py --level` の単独報告を使える。N256 では共通の 1,933 試行（256、490、708、479 回）と 22 項目が一致した。

## 別の反転・再載荷経路での確認

2026 年 12 月 13 日 18:42 JST、alternate は全 3 水準が完了した。[再接触までの照合](weighted-alternate-prefix.json)では、N256、512、1,024 でそれぞれ 1,933、2,803、4,811 試行の記録が 100% の元経路と一致した。各水準で共通の 1,024 標本すべての 22 項目が一致し、それぞれ反転工程で変位に差が出た。このため再接触反力の改善を別の例として重複して数えない。

[工程別比較 CSV](weighted-alternate.csv)　[試行と全場の検査](weighted-alternate-report.json)　[上面の反力と滑り](weighted-alternate-comparison.json)　[散逸の履歴](weighted-alternate-carry.json)

- 条件 I と滑りを重くした提案ともに全体 22 / 22、工程別 154 / 154 を満たした。全工程の試行数は 3,167、4,698、8,139 回。条件 I より 17、10、1 回多い。
- 全 1,792 標本での反力の細かい側の水準差は 103.552 → 102.019 mN（1.48% 減）、累積塑性散逸の同じ差は 3.16% 減った。反力の方向余弦は 0.87564 → 0.87282 と下がった。
- 再接触だけでは、細かい側の反力差は 39.99% 減り、累積塑性散逸の差は 0.207% 増えた。これは元経路に対する変更と同じ。4 経路とも再接触の反力の両側の差を減らし、元の判定を維持したが、どの量でも差が小さくなるとは限らない。
