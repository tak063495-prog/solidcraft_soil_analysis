# Griffiths 斜面　4,068 から 4,069 への 1 増分を照合

**保存済みの 4,068/4,096 から、元の最小幅 1/4,096 を一度に加える試行で、力残差比 7.80653×10⁻⁹、最大ひずみ 0.00924282 未満を確認した。** いずれも本体の条件（10⁻⁸、0.05）を満たす。[集計](native-whole/summary.json)　[独立した再生記録](native-whole/replay.jsonl.gz)

この試行は保存した親のコピーで実施した。補正済み変位を Rust の `trial_with_predictor` に渡し、最初の力評価で合格した。自由成分 19,320、材料点 129,600、各 1 分割。最大ひずみも計算した。予測変位を作るための反復は別に必要だった。試行終了時には親状態に戻し、ハッシュを確認している。**本計算の保存位置は 4,068 のまま**。4,069 の状態の正式保存、全重力までの残りの載荷、保持工程、変位差 5% の基準は未確認。

## 変位の作り方

1. [順次載荷で停止した 1/96](NATIVE_PREDICTOR.ja.md) で、直前の 1/112 までの仮の材料履歴をそろえて変位を調べた。割合はすべて停止位置から元の最小幅の何倍を加えたかを表す。[変位方向 v に沿って −1 μm ずらした予測](native-amplitude/summary.json)は 32 回の評価では直交残差の条件を満たさなかった。直近 6 組までの残差と変位から最小二乗で次の変位を予測し、実際の再評価で改善した場合のみ採用した。[追加 18 回の補正](native-resumed/summary.json)で直交残差比 9.12×10⁻¹¹ 未満、力残差比 9.45×10⁻⁹ 未満。変位は全自由度での振幅。[正方向の追加試験](native-mixed/summary.json)と[負方向の不成功例](native-negative/summary.json)も残した。
2. 直近 2 状態を結ぶ割線で仮の予測を作り、1/80、1/64、1/48 へ進めた。[1/32 での最初の予測](native-secant/summary.json)は力残差比 1.01715×10⁻⁸ で未達。割線増分に 0.995 を掛けて再補正し、1/32、1/24、1/16、1/8、1/4 まで試行が通った。[1/2 の試行は未達](native-secant-fine/summary.json)。
3. **ここで一時的に更新した材料履歴を破棄した。** 1/8 と 1/4 の変位を x₈、x₄ とし、x₄ + 6f(x₄ − x₈) を予測値とする。元の親から 4,069/4,096 の荷重を直接与え、毎回材料の必要分割数を計算。v 方向の振幅を固定し、力方向 u に直交する残差比を 10⁻¹⁰ 以下にした。
4. f = 1 で u 方向の残りは +1.69842×10⁻⁵ kN、f = 0.95 で −1.03798×10⁻⁴ kN。異符号の 2 点で残りが 0 となるように変位を線形補間し、再度直交方向を補正した。残っている力を両端の同符号側と置き換えながら繰り返し、次の結果を得た。

|補間回数|全体の力残差比|元の力の条件|
|---:|---:|---|
|1|1.020039×10⁻⁷|未達|
|2|4.268931×10⁻⁸|未達|
|3|1.813467×10⁻⁸|未達|
|4|7.806530×10⁻⁹|合格|

## 再検査と残件

[採用候補の変位差](native-whole/root-3.bin.gz)は、[元の検査位置](force_session.py)を起点とした自由成分順のリトルエンディアン binary64。親変位に直接加えるファイルではない。計算の再開用ファイルにも使えない。新たに保存する場合は正規の状態更新、荷重、割線、進捗、材料の一致を調べる必要がある。

検査の途中で、割線係数 0.90 と直接予測 0.80 の試験が中断した。直接予測では以前の固定分割数を超える点が 54 点あり検査用実行ファイルの制限で停止した。未完の点を除き、それまでの完了点を別プロセスで再評価した。現行の探索範囲から中断した末尾を除いた。初版の満幅検査では同じ荷重に戻ると入力待ちになったため終了し、検査用の入口に入るのを 1 プロセス 1 回に限定して再ビルドした。最終判定には修正後の独立した再生を用いた。これらの変更は本体のソルバーには導入していない。

保存記録の試験は次のとおり。

~~~powershell
$l = 'interim/2026-12-13-slope-linear'
python -m unittest discover -s $l -p 'test_force*.py'
~~~

新たに計算する場合は [直前の検査](NATIVE_PREDICTOR.ja.md) の runs/follow、runs/pilot、runs/curve と同じ入力を用いる。出力先は新しいディレクトリを指定する。作業中の中止用ファイルは runs/follow/stop または runs/whole/stop。検索中の記録を再検査する場合は監査プログラムの出力先をその記録の場所として --check を付ける。旧試験の未完部分やビルドの違いにより生のログに差が生じる場合がある。

~~~powershell
python "$l/force_amplitude.py" runs/follow runs/pilot runs/curve runs/shifts
python "$l/force_amplitude.py" runs/follow runs/pilot runs/curve runs/mixed --shifts 3000 5000 7000 10000 --mix
python "$l/force_amplitude.py" runs/follow runs/pilot runs/curve runs/negative --shifts -1500 -1250 -1750 -1900 --mix
python "$l/force_amplitude.py" runs/follow runs/pilot runs/curve runs/resumed --shifts -1000 1000 -250 250 --mix --resume runs/shifts
python "$l/force_secant_path.py" runs/follow runs/pilot runs/curve runs/resumed runs/secant
python "$l/force_secant_path.py" runs/follow runs/pilot runs/curve runs/resumed runs/fine --prefix runs/secant
python "$l/force_direct.py" runs/follow runs/pilot runs/curve runs/fine runs/direct
python "$l/force_whole.py" $job runs/whole
python "$l/force_zero.py" runs/whole runs/pilot runs/curve runs/direct runs/zero
python "$l/force_zero_audit.py" runs/whole runs/pilot runs/curve runs/fine runs/direct runs/zero runs/verified
~~~
