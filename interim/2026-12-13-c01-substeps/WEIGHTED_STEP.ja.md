# C-01　全点接触後の滑りを使った幅の提案

2026 年 12 月 13 日 17:11 JST に設定。開離量 100% の元経路で、[全点接触後に一律に幅を抑える方法](CLOSED_STEP.ja.md)は再接触の細かい側の反力差を小さくしたが、反転と復帰の累積塑性散逸の判定を落とした。そこで、次の幅を決める時だけ滑りの寄与を大きくし、散逸が幅を決めている区間では元の提案を残す。

1. 条件 I の同じ 3 入力、共通座標 1,792 点、残差と滑り・散逸の許容値、最小刻み、各工程 1,787 試行の上限を維持する。全点接触後の一律制限は併用しない。変更は計測用の別ビルドのみに適用する。
2. 再接触工程で受理した全体増分の始点、中間点、細かい側の終点で全 32 点が接触しているとき、滑り誤差と散逸誤差のそれぞれの許容値に対する比を S、W とする。4S > W の場合に限り、前の幅 h から 0.9 h / √(4S) を提案する。係数 4 は滑り誤差が幅の二乗で減るときに幅を半分にする設定。次の基本刻みの境界までを提案幅で割って最も近い正の整数に丸め、残りをその個数に等分する。最小刻みを下回らないようにした上で、元の提案と小さい方を採用する。棄却時の再試行には適用しない。
3. `trace.jsonl` の `path.next` は従来の提案幅を保持する。受理した全試行に対して、この値と判定量から次の目標座標を再構成し、実際の次の行と照合する。元の履歴で従来の全提案と次行の一致を検査した。元の履歴の各時点から 1 回だけこの変更を適用すれば N256 で 21 回、N512 で 13 回、N1,024 で 1 回だけ目標を小さくする。変更後は系列全体を解き直すため、実際の回数は変わり得る。
4. 元の工程別 154 / 154、全工程 22 / 22 を維持することを優先する。その上で、再接触反力の両側の水準差と方向余弦、累積塑性散逸、試行数を照合する。観測次数の上昇だけで改善としない。元条件と一律制限の結果を残す。

## 手順

`$d`、`$w` とスレッド数は[一律制限の手順](CLOSED_STEP.ja.md#検査手順)と同じ。`$y` は別の新規の作業先で、実行中に `$y/stop` を作ると次の試行前に中断する。

```powershell
$y = 'runs/c01-weighted-step'
python "$d/closed_step.py" $w $y --weighted --prepare
if ($LASTEXITCODE) { throw 'build' }
foreach ($n in 256,512,1024) {
    python "$d/closed_step.py" $w $y --weighted --level $n
    if ($LASTEXITCODE) { throw "level $n" }
}
python "$d/closed_audit.py" $w $y "$y/report.json" --weighted
python "$d/closed_audit.py" $w $y "$y/report.json" --weighted --check
python "$d/closed_comparison.py" $w $y --capped "$y/report.json" --output "$y/comparison.json"
python "$d/stage_table.py" "$d/fixed-transfer-original.json" "$y/report.json" "$y/weighted-step.csv"
```
