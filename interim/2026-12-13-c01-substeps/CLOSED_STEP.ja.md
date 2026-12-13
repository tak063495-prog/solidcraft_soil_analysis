# C-01　全点が再接触した後の全体増分の上限

2026 年 12 月 13 日 16:42 JST に事前設定。[合力差への滑りの寄与](FORCE_HISTORY.ja.md)は開離量 100% で、全点が接触して 1〜2 標本後に負の値が大きかった。元経路に限り、特定の時点や点番号を使わずに、全点接触後の全体の刻みが反力の収束に及ぼす影響を調べる。

- [条件 I の元経路](FIXED_TRANSFER.ja.md)の 3 水準を対照とし、開離量 100% の同じ 3 入力を使う。計測用 100 ファイルのうち施工工程の試行部分だけを専用のコピーで変更する。本体の既定挙動は変更しない。
- 再接触工程で直前の確定状態の全 32 点が接触しているとき、全体の試行幅を基本幅の 1/4 以下に制限する。元の提案幅が小さければそのまま使う。開いている点があれば適用しない。工程の共通標本、判定に使う幅、接触則の局所分割、試行回数の上限 1,787、独立再構成と元の残差・滑り・散逸基準は変えない。
- N256、512、1,024 を独立に初めから解く。隣接水準の反力差の両ノルム、観測次数と方向余弦、試行数、7 工程 × 22 場の全判定と工程合計を報告する。1,792 座標の照合と共通な 3 工程の完全一致を確認する。停止や新しい未達も残す。再接触の反力の観測次数が上がっても細かい側の差が増えた場合は改善と見なさない。

## 検査手順

[専用ビルド](closed_step.py)は条件 I の計測時に使った 100 ファイルと実行ファイルが残っている場合に限る。`$w` はその作業先、`$x` は新規の出力先。試験用の上限設定は通常の CLI には追加していない。

```powershell
$d = 'interim/2026-12-13-c01-substeps'
$x = 'runs/c01-closed-step'
$env:OPENBLAS_NUM_THREADS = $env:MKL_NUM_THREADS = $env:OMP_NUM_THREADS = '1'
python "$d/closed_step.py" $w $x --prepare
if ($LASTEXITCODE) { throw 'build' }
foreach ($n in 256,512,1024) {
    python "$d/closed_step.py" $w $x --level $n
    if ($LASTEXITCODE) { throw "level $n" }
}
python "$d/closed_audit.py" $w $x "$x/report.json"
python "$d/closed_audit.py" $w $x "$x/report.json" --check
```

[集計](closed_audit.py)に `--level 256` などを指定すると、その水準のみを照合できる。全 3 水準の結果がそろうまでは工程別の合否は出さない。全点接触は直前に受理した状態の開離点の記録から判定し、棄却した場合は更新しない。試行に上限を適用した条件だけでなく、元の条件では 3 水準すべてで上限を超える試行が存在することも確認した。

計算を止めるには `$x/stop` を作る。専用のソルバーは次の試行前にこのファイルを調べて終了する。途中終了した水準には完走の判定を付けない。既存の水準には書き込まない。

## 2 条件の比較方法

[比較用コード](closed_comparison.py)では、入力、変位を指定した両端面の変位、32 点の接触状態が一致していることを確認する。2 条件で最初に試行幅が変わる前に、共通標本での変位、反力、接触面の相対変位・力密度・滑りまたは試行数が異なれば計算を止める。

全節点の反力に加え、上面 Y 方向の合力を調べる。N256 と N512、N512 と N1,024 の差を別々に扱う。試行幅の変更前の合力差を a、変更後を b とすると、差の二乗和の変化は各標本で (b + a)(b − a) を足し合わせた値になる。変化のうち、接触開始時の基準、自由節点の残差、各区間の滑りによる分を[合力の再構成](FORCE_TRANSFER.ja.md)に従って分ける。その区間から後の標本にも残る滑りは、以後の (b + a) と伝達係数を使って発生した区間に配分する。負の寄与は合力差の二乗和を減らす方向を示す。粗い側と細かい側の差を比較する[従来の分解](FORCE_HISTORY.ja.md)とは符号の意味が異なる。

```powershell
python "$d/closed_comparison.py" $w $x --capped "$x/report.json" --output "$x/comparison.json"
python "$d/closed_comparison.py" $w $x --capped "$x/report.json" --output "$x/comparison.json" --check
python "$d/stage_table.py" "$d/fixed-transfer-original.json" "$x/report.json" "$x/closed-step.csv"
python "$d/stage_table.py" "$d/fixed-transfer-original.json" "$x/report.json" "$x/closed-step.csv" --check
```

[工程別の比較表](stage_table.py)は同じ 3 入力を使った完走結果同士に限る。7 工程 × 22 場と全工程の 22 場の計 176 行を出力する。`base` が元条件で `test` が試験条件。`fine_norm_change` は細かい側の差のノルムの変化（試験条件 − 元条件）。単位は元の保存量に従い、反力は kN。基準値がゼロの比、定義できない次数や方向余弦は空欄。接触状態と材料の戻り先は不一致件数を出す。
