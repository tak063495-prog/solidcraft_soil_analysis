# Griffiths 斜面　停止点から順に載荷したときの変位補正

[力残差比の比較を開く](native-follow/index.html)　[直前の拘束試験](FORCE_NESTED.ja.md)　[確定した斜面の断面図](../2026-12-13-slope-section/live-stop/index.html)

**停止点から元の最小幅の 1/112 まで順に載荷したとき、材料履歴を引き継いで変位を補正すると、力残差比が 1.1644×10⁻⁸ から 9.4152×10⁻⁹ に下がった。次の 1/96 では補正後も 1.0995×10⁻⁸ で停止した。**

これは荷重のごく小さな変化に対する検査。元の計算の確定位置は 4,068/4,096（重力の 99.31640625%）のまま。最小増分 1/4,096、本体の受理条件、保存した材料状態は変更していない。全重力への到達、保持工程、全重力時の変位誤差 5% の判定は未達。斜面の破壊荷重や解の有無は判定していない。

## 比較する荷重と結果

表の左端は停止点から増やす重力の量を元の最小幅で割った値。例えば 1/112 では、重力係数を (4,068 + 1/112) / 4,096 とする。順に載荷する場合にも毎回の目標を停止点から測る。各行の幅を足し合わせない。

各欄は自由な 19,320 成分での力残差比を許容値 10⁻⁸ で割った値。1 以下で力の条件を満たす。判定は丸める前の数値で行った。

|追加量 / 最小幅|元の割線予測|停止点から個別に補正|順に載荷・補正前|順に載荷・補正後|
|---|---:|---:|---:|---:|
|1/256|108.697|0.41011|0.41011|0.41011|
|1/128|217.666|0.82342|0.93798|0.93798|
|1/112|248.851|0.94184|1.16440|0.94152|
|1/96|290.463|1.09992|1.50124|1.09950|
|1/64|436.399|1.65719|—|—|

1. **停止点から個別に補正**。すべて同じ確定状態から計算。1/256、1/128、1/112 では、補正済みの予測を元の試行処理に渡すと最初の評価で力の条件を満たした。最大ひずみは 0.009218 未満で上限 0.05 以内。[各試行の記録](native-proportion/summary.json)
2. **順に載荷**。前の荷重点で釣り合った状態をメモリ内で引き継いだ。上の 3 点の変位を順にそのまま使うと 1/112 で停止。独立に組み立てた検査用の実行ファイルでも、この差を確認した。[再生した荷重・ひずみ・塑性ひずみが変化した点数](native-check/summary.json)
3. **履歴に合わせて再補正**。最初の 2 点は再補正なし。1/112 で 4 回補正し、自由変位の差のノルムは約 0.167 nm。最大ひずみは約 0.00921733。そこから 1/96 を試すと 4 回の補正で約 0.258 nm 変化したが、力の条件を満たさなかった。最後の点を新しい材料状態として採用していない。[全 4 点の記録](native-follow/summary.json)

## 計算上の区別

- [荷重と変位を一緒に補正した試験](force_branch.py)では、親変位と以前の [40 μm の点](FORCE_PATH.ja.md)の間を 1/64、1/256 に分けた最初の予測で、全体の力残差を減らす線探索が止まった。[荷重を固定した比較](force_micro.py)では 5 条件とも 12 回の評価で補正方向に直交する成分の残差比を 10⁻¹⁰ 以下にできなかった。全体の力残差比だけが小さい場合も失敗に残した。[分割を固定した記録](force-micro/summary.json)
- [今回の変位予測](force_native_path.py)では、物体力と解放荷重から各目標の外力を作り直し、129,600 材料点の必要分割数を毎回計算した。今回の 5 点では各点 1 分割。第 7 求解直前の延べ 135,855 分割を使う場合との力の差も同一変位で比較した。
- 補正には K d + u λ = r、vᵀd = 0 を使用。u、v は[以前の力方向と変位方向](FORCE_PATH.ja.md)。補助方程式の相対残差を倍精度と整数内積の両方で 10⁻¹⁰ 以下と確認してから補正に使う。直交成分の目標も 10⁻¹⁰ のまま。診断の最大評価回数を 12 から 32 に増やした。5 点で 14〜16 回の補正を要した。分割数と評価回数の両方が異なるので改善をどちらか一方に帰していない。
- [元の試行処理での確認](force_native.rs.inc)では補正後に u 方向も含む全体の力残差を使う。条件を満たした候補が Newton 反復 0 回で戻ること、変位と残差が一致することをチェックする。予測のための補助計算は、本体の線形求解の成功件数に含めない。
- [順に載荷する検査](force_follow.py)は試行処理と最大ひずみの両方に合格した状態だけを一時的に引き継ぐ。[別プロセスでの再生](force_follow_audit.py)で補正前後の残差、更新後のひずみ、終了時に元の親状態のハッシュが変わらないことを照合した。保存した変位は診断用の差分であり、本体の再開用チェックポイントには使用できない。

## 再現

[力の比較の手順](FORCE_PATH.ja.md)で `$job`、`$map`、runs/lab、runs/pilot、runs/curve を用意する。同じ環境で使う空の出力先が必要。停止する場合は実行中の検査用フォルダー（runs/lab、runs/native、runs/chain、runs/follow のいずれか）に空の stop ファイルを置く。検査は元のジョブを読み取るだけである。

~~~powershell
$l = 'interim/2026-12-13-slope-linear'
foreach ($n in 64,256) {
    python "$l/force_branch.py" $job $map runs/lab runs/pilot runs/curve "runs/control-$n" --divisor $n
}
python "$l/force_micro.py" $job $map runs/lab runs/pilot runs/curve runs/micro
python "$l/force_near_audit.py" runs/lab runs/control-64 runs/control-256 runs/micro "$l/force-micro" --check
python "$l/force_native.py" $job runs/native
python "$l/force_native_path.py" $job $map runs/native runs/pilot runs/curve runs/main --divisors 128 64 256
python "$l/force_native_path.py" $job $map runs/native runs/pilot runs/curve runs/extra --divisors 112 96
python "$l/force_native_audit.py" runs/native runs/main runs/extra "$l/native-proportion" --check
python "$l/force_chain.py" $job runs/chain
python "$l/force_chain_report.py" $job $map runs/chain "$l/native-check" --check
python "$l/force_follow.py" $job runs/follow
python "$l/force_follow_path.py" runs/follow runs/pilot runs/curve runs/track
python "$l/force_follow_audit.py" runs/follow runs/track "$l/native-follow" --check
~~~

ビルドした実行ファイルのハッシュを記録しているため、別のコンパイラーやディレクトリで生成したログが同じバイト列になるとは限らない。保存した記録の検査と画面の確認は以下で実行できる。

~~~powershell
python -m unittest discover -s $l -p 'test_force*.py'
python "$l/force_follow_view.py" --check
python "$l/verify_force_follow.py" 'C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe'
~~~
