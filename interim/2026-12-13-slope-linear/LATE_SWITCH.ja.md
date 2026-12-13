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
