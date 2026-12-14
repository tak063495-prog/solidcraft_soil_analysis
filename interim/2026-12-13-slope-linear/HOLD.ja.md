# 斜面の初期釣合いを途中停止なしで再計算する

[661 節点の変位比較と CSV](held-nodes.html) ・ [断面と増分履歴](accepted-gravity/index.html) ・ [再開系列の計算条件](BRIDGE.ja.md) ・ [28 増分と保持の照合結果](hold-replay/4096.json)

## どこまで確かめたか

4,800 要素の診断計算が全重力に達し、保持工程を完了した。全重力の変位は奥行きごとの 5% 基準に合格した。別に確認する奥行き方向の最大差は、1% 基準を満たしていない。

| 指標 | 計算値 | 基準 | 判定 |
| --- | ---: | ---: | --- |
| 奥行き 0 m での相対 L² 誤差 | 1.973% | 5% 以下 | 合格 |
| 奥行き 0.5 m での相対 L² 誤差 | 1.989% | 5% 以下 | 合格 |
| 奥行き 1 m での相対 L² 誤差 | 2.003% | 5% 以下 | 合格 |
| 最大変位誤差 / 参照変位の最大値 | 4.455% | 10% 以下 | 合格 |
| 奥行き方向の最大差 / 参照変位の最大値 | 1.754% | 1% 以下 | 未達 |

[変位比較](held-nodes.html) の「節点 102」の横にある奥行き 0 m、1 m のボタンで、差が最大になった同じ点を切り替えられる。x = 31 m、z = 0.5 m で変位ベクトルの差の大きさは 0.2182 mm。上の選択欄で 1,200 要素の 2 ケースにも切り替えられる。各断面の相対 L² 誤差には 661 点すべての x・z 成分を使い、最大値を使う下 2 行とは分けて判定した。[数値と判定](full-gravity/level.json) ・ [誤差の内訳](full-gravity/modes.json)

## 釣り合いと途中保存の照合

4,068/4,096 の確定状態から 28 増分を続けて再計算した。[4,091](hold-replay/4091.json) と [4,094](hold-replay/4094.json) までの検査に続き、4,096 まで全増分の変位、力残差比、親状態、荷重、解放荷重、試行履歴を照合した。最後の材料状態を含む確定状態のハッシュと全試行のハッシュも一致した。

全重力での初期釣合いと保持の両時点で、力残差比は 3.36363401×10⁻⁹。129,600 積分点の応力から別に組み立てた値は 3.36363397×10⁻⁹ で、どちらも基準 1×10⁻⁸ 以下。最大工学ひずみは 0.01084626 で上限 0.05 以下だった。[独立検査の記録](full-gravity/independent.json)

1 増分ずつ保存した系列では、各ファイルに作成時の実行ファイルの識別子が含まれている。保持工程用には別の実行ファイルを用意し、元の実行ファイルもチェックポイントも変更していない。再計算には停止直前の状態と、各増分の予測変位の自由成分だけを渡す。材料状態や応力はソルバーが改めて計算する。

## 手元に残した記録の検査

~~~powershell
$l = 'interim/2026-12-13-slope-linear'
python -m unittest discover -s $l -p 'test_bridge_hold.py'
$g = 'interim/2026-12-12-griffiths-levels'
python "$g/retain.py" "$l/full-gravity"
python "$g/node_map.py" "$l/held-nodes.html" "$l/full-gravity" "$g/xy1-ny1" "$g/diagnostic-xy1-secant" --check
python -m unittest discover -s $g -p 'test_node_map.py'
~~~

検査は [保持用ビルドの情報](hold-replay/build.json) と [各増分の記録](accepted-gravity/build.json) の整合性も確認する。二つのビルドでソースが異なるのは、入力する予測変位と停止位置を制御する Rust モジュールだけ。入力と元のソルバーの版は同一。

## 再計算

元の r500 ジョブから作った専用ビルドがある作業場所で実行する。ビルドと計算の出力先は新しいディレクトリを指定する。途中で中止する場合は保持用ビルド先か計算出力先の直下に stop という空ファイルを作成する。前の系列の保存結果は変更されない。

~~~powershell
$b = 'runs/water/weekly'
$hold = 'runs/hold-new'
$root = 'runs/replay-new'
python "$l/bridge_hold_build.py" "$b/accepted-solver" $hold
python "$l/bridge_hold.py" $hold "$root/through-4094" 4094
python "$l/bridge_hold.py" $hold "$root/through-4094" 4094 --check
python "$l/bridge_hold_record.py" $hold "$root/through-4094" 4094 --output "$root/evidence"
~~~

## 全重力での再計算と検査

4,096 まで連続して保存・照合された予測値が必要。全重力の指定時だけ、初期釣合いに続いて元の保持工程まで実行する。判定用の入力は 3 水準の元の入力から再生成し、r500 の診断条件との一致を検査する。独立検査では節点・積分点の出力を読み戻し、奥行き 0、0.5、1 m ごとに同じ 661 点を比較する。いずれかの相対 L² 誤差が 5% を超えたときは、検査済みの結果を残して判定処理が終了コード 1 を返す。

~~~powershell
$g = 'interim/2026-12-12-griffiths-levels'
python "$g/bridge_grade.py" prepare $hold "$root/levels"
python "$l/bridge_hold.py" $hold "$root/through-4096" 4096
python "$l/bridge_hold.py" $hold "$root/through-4096" 4096 --check
python "$l/bridge_hold_record.py" $hold "$root/through-4096" 4096 --output "$root/evidence"
python "$g/bridge_grade.py" grade $hold "$root/levels" "$root/through-4096" "$root/report" "$root/checked"
~~~

この別系列は 4,800 要素での診断に限定する。元の 3 水準を使った空間収束や安全率の判定とは区別する。
