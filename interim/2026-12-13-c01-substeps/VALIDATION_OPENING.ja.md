# C-01　開離量を 90% に変えて設定を固定したまま検査する

2026 年 12 月 13 日 13:54 JST に決定。[開離量 80% の条件 I](MID_RECLOSURE.ja.md)は 9 条件を比べた上で得られた。別の開離量でも同じ結果になるかを調べるため、80% と元の 100% の中間を用いる。検査用に開離量だけを変更し、合否を見て分割下限を調整し直さない。

- 比較元の集計識別値を [validation_opening.py](validation_opening.py) で固定。開離工程の `target_factor` だけを 0.8 から 0.9 に変更。再接触下限は 3N/64、再載荷下限は N/16、開離の最小刻みは 1/(262,144 N)。実行ファイルは条件 I と同一。初期釣合いとせん断で試行列および 22 場が一致することを確認する。
- N1,024、512、256 を初期状態から解く。受理時の力の残差、滑り、散逸、棄却時の復元、1 工程 1,787 試行の上限を保持。1,792 座標の全体 22 場と工程別 154 項目を検査し、途中停止や未達を含めて報告する。独立の力の再構成を維持する。空間収束と別の材料への適用性は別途検査が必要。

```powershell
$d = 'interim/2026-12-13-c01-substeps'
# $results は条件 I までの入力と出力を含む作業先
foreach ($n in 1024,512,256) {
  python "$d/validation_opening.py" $results --level $n
  if ($LASTEXITCODE) { throw $n }
}
python "$d/validation_opening.py" $results --audit "$results/opening-90.json"
```
