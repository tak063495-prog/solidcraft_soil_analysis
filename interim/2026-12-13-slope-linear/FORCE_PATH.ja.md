# Griffiths 斜面　直交成分で予測した後に残る力

[補正を分けた比較](FORCE_PROJECTION.ja.md)の結果から、材料の計算を繰り返し呼べる[検査用の実行ファイル](force_lab.py)を用意した。元の計算の初期釣合いは 4,068/4,096 で停止したまま。以下は再始動 500 のジョブだけを使った診断である。[再始動 300 の経路との比較](../2026-12-13-slope-section/LIVE_STOP.ja.md)も参照。

## 全体の力残差比

[計算結果](force-path/summary.json)　[予測の履歴](force-path/pilot.jsonl.gz)　[振幅ごとの履歴](force-path/curve.jsonl.gz)

4,069/4,096 を目標に、変位の予測を 4 回更新した。毎回の接線に対して、左特異ベクトル u に沿った力を除いた補助方程式を解き、右特異ベクトル v 方向の変位を除いた。補助方程式の残差比を 10⁻¹⁰ 以下にした上で、全自由度の力残差比が下がる変位だけを次の予測に使った。元の線形方程式に対する残差比も別に記録した。補助方程式の解を元の線形求解の成功として数えていない。

|予測の更新回数|全体の力残差比|
|---:|---:|
|0|1.1891722×10⁻⁴|
|1|3.2742409×10⁻⁵|
|2|4.7109668×10⁻⁶|
|3|1.2277359×10⁻⁶|
|4|1.2182779×10⁻⁶|

5 回目は補正幅を 1/16,384 まで縮めても十分な減少がなかった。4 回目の接線から求めた u と v を固定し、この点から v 方向に指定の振幅だけ変位を動かした。各振幅で直交方向の力残差比が 10⁻¹⁰ 以下になるように調整した。振幅は 19,320 自由度をまとめた方向に沿う変位で、単独の節点の変位とは異なる。

|振幅（μm）|u に沿って残る力（kN）|全体の力残差比|
|---:|---:|---:|
|−400|1.26387×10⁻⁴|1.86166×10⁻⁶|
|−100|8.68314×10⁻⁵|1.27901×10⁻⁶|
|0|8.27080×10⁻⁵|1.21828×10⁻⁶|
|40|8.18611×10⁻⁵|1.20580×10⁻⁶|
|100|8.21369×10⁻⁵|1.20987×10⁻⁶|
|400|9.72203×10⁻⁵|1.43204×10⁻⁶|

直交方向が釣り合った全 11 点で残る力は同符号だった。最小でも基準 10⁻⁸ の約 121 倍。+800 μm の予測は分割不足、−800 μm は直交方向が釣り合わず比較対象から除外した。特定の分割と振幅を調べた結果であり、解が存在しないことや斜面の崩壊を示すものではない。

## 荷重を変えた診断

この斜面は初期応力と指定変位がゼロで、自重に比例して荷重ベクトルが変わる。元の確定荷重と基準ノルムでこの関係を照合した。診断では同じ確定状態から材料を再計算し、分割数は第 7 求解直前の値に固定した。分割が足りない候補は棄却した。

- [振幅を固定して荷重も未知数とした計算](force-path/gravity.jsonl.gz)では、8 条件中 7 件が補助方程式の線形残差比 10⁻¹⁰ を超えた。残る −100 μm も線探索で停止した。[荷重だけを親の値に戻して開始した試行](force-path/continuation.jsonl.gz)でも振幅 0 で線探索が止まり、後続の振幅には進まなかった。
- [短い増分の診断](force-path/fractions.json)では、親変位から開始した。元の最小増分の 1/2 と 1/4 の荷重で、疎 LU 解の残差比を倍精度と整数演算の両方で照合した。1/2 は力残差比 7.04205×10⁻⁵ で線探索が停止。1/4 は 3.53177×10⁻⁵ で第 5 求解が線形判定を通過しなかった。元の最小幅と判定は変更していない。

## 再現と検査

`$job` は[再始動 500 の停止ジョブ](SECANT_WEIGHT.ja.md)、`$map` は[節点対応表の作業先](STEP_DIRECTIONS.ja.md)。Windows の検証環境では OpenBLAS・MKL・OpenMP のスレッド数を 1 にした。Rust のオフラインビルドと Python の NumPy、SciPy、ijson を使う。出力先は新規のフォルダーを指定する。診断中は `runs/lab/stop` に空ファイルを置くと停止する。

~~~powershell
$l = 'interim/2026-12-13-slope-linear'
python "$l/force_lab.py" runs/lab $job
python "$l/force_predictor.py" runs/lab runs/pilot
python "$l/force_curve.py" runs/lab runs/pilot runs/curve
python "$l/force_gravity.py" $job $map runs/lab runs/pilot runs/curve runs/gravity
python "$l/force_gravity.py" $job $map runs/lab runs/pilot runs/curve runs/continuation --continuation
python "$l/force_fraction.py" $job $map runs/lab runs/half --fraction 0.5
python "$l/force_fraction.py" $job $map runs/lab runs/quarter --fraction 0.25
python "$l/force_report.py" $job $map runs/lab runs/pilot runs/curve runs/gravity runs/continuation runs/verified
python "$l/force_fraction_audit.py" runs/lab runs/half runs/quarter runs/verified
~~~

最後の 2 行には `--check` が使える。計算環境やビルドでバイナリ識別子と数値の下位桁が変わり得る。[別プロセスでの再評価](force-path/repeat.jsonl.gz)では最初の行列と右辺のハッシュ、予測後と全 11 点の力残差、終了後の親状態を照合した。短い増分は保存した線形判定と線探索の履歴を検査した。

[補正方向の剛性が反転する位置](TANGENT_MAP.ja.md)では振幅 40 μm と 100 μm の差を全 129,600 積分点に分けた。材料の戻り先が異なる 96 点と、戻り先は同じで接線だけが変わる点の寄与を分けて確認できる。

[重力と変位を別々に固定した試験](FORCE_NESTED.ja.md)では、最小幅の 1/4 で全体の力残差比を 2.15×10⁻⁷ まで下げた。直交成分を釣り合わせても元の判定には届いていない。
