# C-01 再載荷だけで接触点の分割を増やす

2026 年 12 月 13 日 10:26 JST に条件を設定した。[復帰時の累積散逸の分析](DISSIPATION.ja.md)で、開始時に引き継いだ水準差が既に逆方向だったため、直前の再載荷で接触則の積分を細かくした場合を調べる。

- [初期体積から間隙比を評価する専用版](REFERENCE_VOLUME.ja.md)が比較元。元経路に限る。再載荷工程でのみ N256、512、1,024 の局所分割下限を 8、16、32 から 16、32、64 に倍増する。全体の最小・初期刻み、残差、滑り・散逸の上限、工程ごとの試行上限 1,787 回、他の工程の局所下限と全入力は同じ値を使う。工程番号と名前の両方を確認する。これは原因を絞る実験で、工程名で分岐する変更を本体に組み込まない。
- 各水準の再載荷開始前の全履歴、全体の採否と試行区間、7 工程 × 256 座標の 22 場を照合する。実際に変わった値と独立に再構成した力・釣合いを調べ、累積散逸の判定はそのまま維持する。新しく未達になった場と停止があれば併記する。
- 反転までの場をそのままに、再載荷中の散逸増加の水準差だけを仮に半分にすると、復帰工程の方向余弦は −0.4283 から約 0.904 になる。これは過去の履歴を使った感度計算で、実測値や収束の保証ではない。実際の判定には 3 水準を最初から解き直した結果を使う。

## 再計算と保存時の検査

`$base` は [専用ドライバーと全比較元](CURRENT.ja.md)、`$reference` は [初期体積版の 3 水準](REFERENCE_VOLUME.ja.md)。両方の生データを保持した環境で、新しい作業先を使う。再載荷の前までの試行は各水準 2,205、3,329、5,844 件で、棄却も含めて JSONL の各行の一致を求める。

```powershell
$d = 'interim/2026-12-13-c01-substeps'
$base = 'runs/water/c01-current'
$reference = 'runs/water/weekly/c01-reference-volume'
$w = 'runs/c01-reload-next'
python "$d/reload.py" $base $w
if ($LASTEXITCODE) { throw 'build' }
foreach ($n in 1024,512,256) {
    python "$d/reload.py" $base $w --level $n
    if ($LASTEXITCODE) { throw "N$n" }
}
python "$d/reload.py" $base $w --audit "$w/reload.json" --reference $reference
python -m unittest discover -s $d
```

`comparisons` は元の専用ドライバーとの比較、`seed_comparisons` は初期体積版との比較。感度計算は `sensitivity` に区別して記録し、合否には使わない。
