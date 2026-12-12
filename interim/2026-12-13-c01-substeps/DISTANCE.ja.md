# 閉合時の距離条件だけを変更した場合の元経路・別経路での再試験

2026 年 12 月 13 日 06:40 JST に設定した。開離量を 80% にした経路の[要因比較](FACTORS.ja.md)で距離条件だけの変更でも全域 22 場を満たした。元経路と別経路で同じことが言えるかを調べる。

- 直前と同じ `distance` のビルドを再利用する。閉合時の 2 次式のまま、両端から最小刻みを超える候補を使う。片側勾配を使わない。
- [本体修正後の両方の変更を含む計算](CURRENT.ja.md)と入力、ソース、試行上限 1,787 / 工程、滑り・散逸・力の許容値を照合する。全体分割 256、512、1,024 に対し局所下限は 8、16、32。元・別経路をそれぞれ初期状態から解く。
- 完走時には既存の 7 工程の共通 1,792 座標の 22 場を判定し、各工程の未達と試行回数も開示する。両経路で同一入力となる最初の 4 工程は全場の値を突き合わせる。候補判定・棄却・復元、力の独立検査を維持する。失敗時と時間制限による未完了時も記録する。既定ソルバーを変更しない。

## 再現

[要因比較の手順](FACTORS.ja.md)で計算した `$current` と `$work` のうち `distance` 版を使う。`$work` の直下に元・別経路の 6 フォルダーを新たに作る。N1,024 は局所下限 32 が既定なので単独で指定する。

```powershell
$d = 'interim/2026-12-13-c01-substeps'
$work = 'runs/c01-distance'
foreach ($route in 'original','alternate') {
  python "$d/uniform.py" $work --route $route --level 1024
  if ($LASTEXITCODE) { throw $route }
  foreach ($n in 512,256) {
    python "$d/uniform.py" $work --route $route --level $n --refine-local
    if ($LASTEXITCODE) { throw "$route $n" }
  }
}
python "$d/distance_audit.py" $current $work
```

[検査スクリプト](distance_audit.py)は 80% の経路と実行ファイルが同じかを確認し、元・別経路の水準間比較と両方変更した場合との差を `$work/distance-paths.json` に出力する。既存の集計処理を共有し、変更前後で両方変更した場合の 6 件の生データを再集計して、全場、全試行数、独立残差等の集計が一致することを確認した。
