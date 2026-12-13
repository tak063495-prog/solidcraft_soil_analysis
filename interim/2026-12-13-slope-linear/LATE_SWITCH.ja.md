# Griffiths 斜面　99.31640625% の最小増分から切り替えを調べる

12 月 14 日 02:55 JST に条件を設定。再始動 500 の計算が 4,068/4,096 から 4,069/4,096 を目指したとき、最小幅でも 10 回目の GMRES が 3,000 反復で真の残差比 6.789×10⁻¹⁰ となり停止した。最初の 9 回の GMRES は最大 1,001 反復だった。

元の失敗結果を別フォルダーに複製する。最後の棄却記録だけをメモリ上で外し、同じ荷重を 1 増分だけ調べる。最初の 3 周（計 1,500 反復）を ILU(0) とし、次の再始動から ILUT（しきい値 0.001、各側 200）へ切り替える。元の 9 回の求解と直後の Newton 判定を実行時間以外照合する。合計 3,000 反復の上限、再始動 500、真の線形残差比 10⁻¹⁰、力残差比 10⁻⁸、Newton 上限 35、材料則と最小増分を変えない。受理しても途中保存として発行しない。元の停止と 5% 未達の記録は維持する。

## しきい値 0.001、各側 200 の結果

[集計](late-switch-evidence/summary.json)　[最後の増分の元記録](late-switch-evidence/original.jsonl.gz)　[独立試行](late-switch-evidence/switch.jsonl.gz)

最初の 9 回の求解と、その前後の Newton 反復を含む 20 件が時間以外一致した。10 回目は切り替えを指定しても 3,000 反復で停止した。真の残差比は 2.845×10⁻¹⁰ で、なお許容値を超えている。9 回の求解 7,390 反復と打ち切りの 3,000 反復を合わせて 10,390 反復。打ち切った求解には線形報告が発行されないので、集計の切り替え回数は完了分のみを数える。確定状態のハッシュに変化はない。

## 次の比較条件

03:03 JST に次の条件を設定した。再始動 500、切り替えまで 3 周のまま、ILUT のしきい値を 0.0001、保持の上限を各側 400 にする。10 回目の元行列と右辺を記録し、10 回目以降の真の線形残差比を元の収束判定の時点で記録する。反復の追加や打ち切り後の解の採用は行わない。元の許容値と最小増分を維持する。

## 再現

[停止時の 11 断面](../2026-12-13-slope-section/r500-stop/index.html)を作成した失敗ジョブのフォルダーを `$job` に設定する。出力先はそれぞれ新しいフォルダーを指定する。途中停止を要求する場合は作業先の直下に空の `stop` ファイルを作成する。出力には実行時間を含むため、照合には再現時に作成した記録を使う。

~~~powershell
$l = 'interim/2026-12-13-slope-linear'
$work = 'runs/probe-4068'
$evidence = 'runs/probe-4068-check'
python "$l/late_switch.py" $work $job
if ($LASTEXITCODE) { throw 'switch' }
python "$l/late_switch_audit.py" $job $work $evidence
python "$l/late_switch_audit.py" $job $work $evidence --check
python -m unittest discover -s $l -p test_late_switch.py
$denser = 'runs/probe-4068-denser'
python "$l/late_matrix.py" $denser $job
~~~

## 線形方程式だけを独立に検査する条件

03:05 JST に設定。10 回目の係数行列と右辺を変えず、疎行列の直接法（SuperLU の COLAMD 順序、対角ピボットのしきい値 1、平衡化なし）で比較する。係数・右辺・解の二進浮動小数点数から整数演算で残差を評価する。直接法の解そのものと、その残差で補正した 1 回後、2 回後の値をすべて残す。残差比 10⁻¹⁰ を維持し、この独立な線形解を元のジョブに取り込まない。

### 10 回目の方程式での結果

[比較結果](late-direct.json)　[計算](late_linear.py)　[試験](test_late_linear.py)

未知量 19,320、格納要素 861,944 の行列と右辺を二進形式で保存した。比較したのは元の係数行列の方程式。補正残差は各ベクトルと行列の二進浮動小数点数を共通の 2 のべき乗と整数に分け、行ごとの積和を整数で計算して求めた。最後のノルムの比も二乗して整数で判定した。表は 4 桁の概数。

|補正回数|倍精度の積和での残差比|整数の積和での残差比|
|---:|---:|---:|
|0|1.512×10⁻¹⁰|1.366×10⁻¹⁰|
|1|7.740×10⁻¹¹|3.666×10⁻¹¹|
|2|7.740×10⁻¹¹|3.666×10⁻¹¹|

1 回補正した解は両方の評価で 10⁻¹⁰ を下回った。2 回目の補正後は解ベクトルが 1 回目とビット単位で一致した。元の係数行列に対して基準を満たす倍精度の解を表現できる。一方、直接法は下三角と上三角に各約 397 万要素を使った。この試験だけから反復法での収束や、元の非線形増分の受理は判定できない。

~~~powershell
python "$l/late_linear.py" $job $denser "$l/late-direct.json" --check
python -m unittest discover -s $l -p test_late_linear.py
~~~

記録には SciPy、NumPy の版と解ベクトルのハッシュが含まれる。異なる環境で比較するときは出力先を新しいファイルにし、`--check` を省く。

### 再始動時の残差と更新量の計算

03:11 JST に、同じ行列と右辺、しきい値 0.0001、保持数 400 で独立の線形試験を開始した。最初の 1,500 反復の後だけ、元の行列で積と和の丸めを補償してから行ごとにスケーリングする。Krylov 基底からなる更新量を先に計算し、前の周の解に 1 回だけ加える。元の倍精度の終了判定と反復数の上限は維持する。

03:12 JST に、この変更を同じ最小増分の全 Newton 反復で試す条件を設定した。前の密な ILUT と同じ入力と保持数を使い、再始動時の計算だけを変更する。10 回目の線形方程式の行列・右辺も比較する。最初の 3 周、許容値、反復上限、最小幅、材料分割の規則に変更はない。

## 同じ行列での再始動の比較結果

[しきい値 0.0001、各側 400 の結果](late-denser-evidence/summary.json)　[残差を補償した場合](refine-evidence/summary.json)　[残差の照合処理](refine_check.py)

|反復|密な ILUT のみ|密な ILUT と再始動時の補償|
|---:|---:|---:|
|500|2.908×10⁻⁸|2.908×10⁻⁸|
|1,000|7.398×10⁻¹⁰|7.398×10⁻¹⁰|
|1,500|7.300×10⁻¹⁰|7.300×10⁻¹⁰|
|1,501|未収束|7.800×10⁻¹¹ で収束|
|3,000|1.784×10⁻¹⁰ で上限|終了済み|

密な ILUT だけでは最良の真残差比も 1.027×10⁻¹⁰ で、10 回目の求解が上限に達した。**再始動時の残差と更新の計算を変更すると、取り出した線形方程式は 1,501 反復で収束した**。最初の 1,500 反復までに記録した全 714 件が一致した。解ベクトルを読み戻し、独立な倍精度の積和で 7.800×10⁻¹¹、整数演算で 3.7621×10⁻¹¹ 以下であることを確認した。二つの変更の寄与は分離していない。非線形増分や斜面全体の収束については別の検査が必要。

~~~powershell
python "$l/late_matrix_audit.py" $job $denser runs/new-denser-check "$l/late-direct.json"
$linear = 'runs/probe-4068-linear'
python "$l/refine_restart.py" $linear $denser
if ($LASTEXITCODE) { throw 'refinement' }
python "$l/refine_check.py" $linear runs/new-linear-check
python "$l/refine_check.py" $linear runs/new-linear-check --check
$refined = 'runs/probe-4068-refined'
python "$l/late_matrix.py" $refined $job --refined
if ($LASTEXITCODE) { throw 'increment' }
python "$l/late_matrix_audit.py" $job $refined runs/new-refined-check "$l/late-direct.json" --refined
~~~

独立の線形試験には保存した `tenth.bin` と、その計測用ビルドで作成した Rust の依存ライブラリが必要。入力ハッシュとソースを照合する。同じ実行環境で比較する場合は、実行先のフォルダー名を変更してもよい。

## 開発版の公開 API での再検査

[再始動時の補償設定](../../docs/GMRES_ILUT.ja.md)を追加した開発版の [ライブラリを直接呼び出し](check_compensated.rs)、同じ 19,320 自由度の方程式を検査した。[結果](compensated-library.json)は、隔離した試験と 715 件の残差記録および全解成分が一致。真の残差比 7.800×10⁻¹¹、1,501 反復、再始動 3 回である。補償を指定しない従来の設定の計算方法と保存形式は維持している。

~~~powershell
$target = 'runs/compensated-target'
cargo build --locked --release --target-dir $target --bin soil-fem-3d
python "$l/check_compensated.py" $target $denser runs/library-test runs/library-check.json
python "$l/check_compensated.py" $target $denser runs/library-test runs/library-check.json --check
~~~

ライブラリの保存先には、このビルドで作成した `libsoil_fem_3d` の rlib が 1 ファイルだけある新しいフォルダーを使う。

## 最小幅の非線形増分の再検査結果

[全 17 回の線形求解を含む集計](late-refined-evidence/summary.json)　[試行履歴](late-refined-evidence/trace.jsonl.gz)

**10 回目の線形求解は通過し、増分は 17 回目で棄却された。** 10 回目は行列と右辺の SHA-256、および 715 件の真の残差比が独立試験と一致した。16 回目までの補正を行った後の相対力残差は 1.3033×10⁻⁴ で、元の 10⁻⁸ には届いていない。最大材料分割数は 10 回目の線形求解の後に 10 から 60 に増えた。

17 回目の求解で記録した最小の真残差比は 1.00349×10⁻¹⁰。2,000、2,500、3,000 反復でいずれも 1.01490×10⁻¹⁰ だった。許容値は変えず、棄却後に確定状態のハッシュが出発点と一致することを確認した。合計 GMRES 反復は 19,398 回。細分化前の 4/4,096 と 2/4,096 は元の試行のままであり、この記録では新しい設定で解いていない。
