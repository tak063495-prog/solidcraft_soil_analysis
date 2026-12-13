# C-01　再接触だけをさらに細分する

2026 年 12 月 13 日 13:07 JST に条件を設定した。開離量 80% で[条件 C](BOUNDARY_OPTIONS.ja.md) は再接触の反力のみ未達、[条件 D](RECONTACT_FLOOR.ja.md) は反力が改善したが、その後の 3 工程で累積塑性散逸が未達だった。開離や最初のせん断を変えた E、F は別の未達を生じた。そこで G は D の開離までの経路を維持し、再接触時の局所分割下限だけを変える。

- D の設定から `settings.boundary_refinements.recontact.minimum_contact_substeps` を N/16 から N/8（32、64、128）にする。C、D、G で再接触の下限だけが等比で変わる。全工程を最初から解く。初期釣合い、せん断、開離までの試行と全 22 場が D と同一か調べる。
- 1 工程あたり 1,787 試行、荷重・力・滑り・散逸の上限は同じ。停止を含む全 3 水準を記録し、7 工程 × 22 場と全 1,792 座標の判定を併記する。再接触後の差を調べる際にも、元の累積量の判定を維持する。実行ファイルと元の記録は固定する。

```powershell
$d = 'interim/2026-12-13-c01-substeps'
# $results は条件 C、D を検査した作業先
foreach ($n in 1024,512,256) {
  python "$d/closing_refinement.py" $results --level $n
  if ($LASTEXITCODE) { throw $n }
}
python "$d/closing_refinement.py" $results --audit "$results/closing-refinement.json"
```
