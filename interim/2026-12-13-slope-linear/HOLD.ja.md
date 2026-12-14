# 斜面の初期釣合いを途中停止なしで再計算する

[断面と増分履歴](accepted-gravity/index.html) ・ [再開系列の計算条件](BRIDGE.ja.md) ・ [26 増分の照合結果](hold-replay/4094.json)

## どこまで確かめたか

4,068/4,096 の確定状態から 4,094/4,096 までの 26 増分を、途中保存を挟まずに計算し直した。[4,091 までの照合](hold-replay/4091.json) に続く検査で、変位が大きく変化した 4,092 を含む。全増分で採用時の変位、力残差比、親状態、荷重、解放荷重、試行履歴を照合した。最後の材料状態を含む確定状態のハッシュと全試行のハッシュも一致した。この区間の照合だけでは全重力での保持や変位の 5% 基準は判定できない。

1 増分ずつ保存した系列では、各ファイルに作成時の実行ファイルの識別子が含まれている。保持工程用には別の実行ファイルを用意し、元の実行ファイルもチェックポイントも変更していない。再計算には停止直前の状態と、各増分の予測変位の自由成分だけを渡す。材料状態や応力はソルバーが改めて計算する。

## 手元に残した記録の検査

~~~powershell
$l = 'interim/2026-12-13-slope-linear'
python -m unittest discover -s $l -p 'test_bridge_hold.py'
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

## 全重力に到達した場合の検査

4,096 まで連続して保存・照合された予測値が必要。全重力の指定時だけ、初期釣合いに続いて元の保持工程まで実行する。判定用の入力は 3 水準の元の入力から再生成し、r500 の診断条件との一致を検査する。独立検査では節点・積分点の出力を読み戻し、奥行き 0、0.5、1 m ごとに同じ 661 点を比較する。いずれかの相対 L² 誤差が 5% を超えたときは、検査済みの結果を残して判定処理が終了コード 1 を返す。

~~~powershell
$g = 'interim/2026-12-12-griffiths-levels'
python "$g/bridge_grade.py" prepare $hold "$root/levels"
python "$l/bridge_hold.py" $hold "$root/through-4096" 4096
python "$g/bridge_grade.py" grade $hold "$root/levels" "$root/through-4096" "$root/report" "$root/checked"
~~~

この別系列は 4,800 要素での診断に限定する。元の 3 水準を使った空間収束や安全率の判定とは区別する。
