# Griffiths 斜面　最初の予測変位と力の残差

12 月 14 日 04:42 JST。[材料分割の上限を設けた検査](PARTITION_LIMIT.ja.md)では、Newton 補正の大きさを抑えても力残差比が 1.31×10⁻⁴ 近くで停滞した。再分割後に補正を短くする試行でも、5 回目の補正幅は 1/16,384 に縮んだ。両者は初期の予測変位が同じだった。

同じ停止点 4,068/4,096 から 4,069/4,096 を目標に、確定変位と従来の割線予測の間を 8 等分する。両端を含む 9 候補の全自由度の力残差比を調べる。従来の予測で確保した材料分割にそろえ、どの候補も必要分割数を満たすことを検査する。材料状態を毎回同じ親から評価し、残差比の最も小さい変位を Newton の初期値にする。同値なら予測側を優先する。

従来の割線予測が最良なら最初の検査で終了し、同じ試行を繰り返さない。それ以外の場合は、分割急増の制限と再分割直後の短い補正を用いた試行と同じ設定で最初の 1 増分だけを調べる。材料・荷重・刻み幅・残差判定と反復上限は固定。元ジョブを変更せず、再開用ファイルは作らない。

## 検査結果

[9 候補と試行の結果](partition-weighted/summary.json)で、最初の力残差比は従来の予測で 4.24054×10⁻⁴、確定変位で 2.44067×10⁻⁴、中間の 1/2 で 2.19871×10⁻⁴ だった。最も小さい 1/4 の 1.99584×10⁻⁴ から始め、線形求解を 6 回通過した。第 7 求解で GMRES が 3,000 回に達した。停止時のソルバー報告値は 2.80080×10⁻¹⁰。力残差比の最小値 1.18917×10⁻⁴ は基準 10⁻⁸ に達せず、確定位置は 4,068/4,096 のまま。

[別の初期値での方向照合](partition-weighted/direction.json)でも、第 7 求解の最終候補の最大節点は 5,657 だった。[元の試行の第 43 求解](STEP_DIRECTIONS.ja.md)との方向余弦は −0.99999706。特異値の推定値は 0.00113220 kN/m、左右の式の相対残差はともに 6.55×10⁻⁸ 以下だった。初期値を変えても、補正がほぼ同じ方向に集中する傾向が残った。これは棄却された増分の診断であり、確定変位には含めない。

## 再現

`$job` と `$probe` は[元の試行](COORDINATES.ja.md)の入力と出力、`runs/direction-map` は[方向の検査](STEP_DIRECTIONS.ja.md)で生成した対応表を使う。

~~~powershell
$l = 'interim/2026-12-13-slope-linear'
python "$l/secant_weight.py" runs/weighted $job
python "$l/partition_audit.py" $job runs/weighted runs/weighted-report --weighted
python "$l/partition_audit.py" $job runs/weighted "$l/partition-weighted" --weighted --check
python "$l/weighted_direction.py" $job $probe runs/weighted runs/direction-map "$l/partition-weighted/direction.json" --check
~~~

第 7 求解の手前で[補正方向を分けて材料計算した比較](FORCE_PROJECTION.ja.md)では、直交成分だけを使うと力残差比が約 72.5% 下がった。基準は引き続き未達。
