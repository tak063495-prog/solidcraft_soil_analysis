# 開離量を元に戻した 2 経路で最小刻みを検証する

2026 年 12 月 13 日 08:47 JST に条件を固定した。[開離量 80%](OPENING.ja.md)では滑りの工程別判定が改善し、再接触時の反力が新たに未達となった。最小刻みを小さくするだけで他の経路でも改善するか、既に通過していた場で悪化が起きるかを両方調べる。

- [従来の 2 経路](CURRENT.ja.md) の専用ビルドと計測版 5bd066b4 をそのまま使い、`settings.minimum_increment` のみを各水準の従来の 1/4 とする。開離量 80% の変更は使わない。試行数上限は 1 工程 1,787。N256、512、1,024 に対する局所分割下限 8、16、32 は変更しない。
- 全 1,792 座標での 22 場、各工程の判定、試行数と停止を比較する。元経路では初期釣合いの間隙比と復帰工程の塑性散逸、別経路では初期釣合いの間隙比が以前の未達。新しい未達もすべて記録する。途中停止の場合は共通範囲の指標を全域の結果と分ける。各場の差の発生位置、閉合候補、接触履歴の復元、独立力残差、滑りと散逸の制限も確認する。
- この 6 計算の中から都合のよい水準を混ぜて採用しない。既定のソルバーは変更しない。

## 再現

`$current` は [比較元](CURRENT.ja.md) と [80% の対照](TRANSFER.ja.md) の入力、ソース、実行ファイルと結果を持つ作業先。各計算は新しいフォルダーを使用する。

```powershell
$d = 'interim/2026-12-13-c01-substeps'
foreach ($r in 'original','alternate') {
  foreach ($n in 1024,512,256) {
    python "$d/precision_transfer.py" $current run $r $n
    if ($LASTEXITCODE) { throw "$r $n" }
  }
}
python "$d/precision_transfer.py" $current audit "$current/precision-transfer.json"
```
