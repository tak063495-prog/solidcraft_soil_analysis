# C-01　開離と再接触の局所分割下限を揃える

12 月 13 日 23:40 JST。[開離中の履歴の寄与](PRESSURE_MEMORY.ja.md)を受け、[滑り重視の開離量 75%](OPENING_75.ja.md) から変えるのは開離工程の接触則の分割下限だけとする。N256、512、1,024 の順に 8、16、32 を 12、24、48 とし、再接触で既に使っている値に揃える。開離前の 2 工程が各水準で同じかを照合し、開離・再接触・全工程の反力と累積塑性散逸の水準差と方向余弦を比較する。

元の実行ファイルと許容値を使用。試行上限 1 工程 1,787 回と全体 22 項目、工程別 154 項目の判定を維持し、停止や悪化も記録する。途中の結果に応じて分割を調整しない。局所仕事の集計上の引き算は適用しない。

~~~powershell
$d = 'interim/2026-12-13-c01-substeps'
$matched = 'runs/new-opening-matched'
python "$d/matched_floor.py" $matched $driver
~~~

`$driver` は [75% の試験](OPENING_75.ja.md) と同じ実行ファイル。新規出力先の直下に空の `stop` を置くと次の水準を開始しない。

## 照合手順

`$out` は滑り重視の 75% での 3 水準の保存先。開離前の全受理点の累積散逸と、最初の 512 標本の全 22 項目を検査する。照合用に生成したファイルは同じコマンドに `--check` を付けると再検査できる。

~~~powershell
python "$d/matched_audit.py" $out $matched runs/new-matched-256.json --level 256
python "$d/matched_audit.py" $out $matched runs/new-matched.json
python -m unittest discover -s $d -p test_matched_floor.py
~~~

[N256 の比較](matched-256.json) では、開離前の 680 受理点と共通の 512 標本で一致した。初めて差が現れたのは開離の標本 1。全 7 工程を完走し、接触状態・材料の復帰先の不一致はなかった。元の設定に比べて試行は 17 回、受理は 27 回減った。単独水準のため精度の判定は保留する。
