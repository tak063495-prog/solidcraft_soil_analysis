# 斜面の再始動 500 で補償を併用する診断条件

[従来の再始動 500](RECHECK_R500.ja.md) は重力 4,068/4,096 で停止した。ここでは各線形求解の 1,500 反復後に [ILUT と残差の補償](../../docs/GMRES_ILUT.ja.md) を同時に有効にする。ILUT のドロップ許容値は 0.0001、片側の追加保持上限は 400。GMRES の反復上限は 3,000、真の相対線形残差は 10⁻¹⁰、Newton の上限は 35、相対力残差は 10⁻⁸ のまま。差分幅 10⁻⁹、割線予測、分割更新時の反復値保持と補正後の再確認も維持する。

[入力検査の記録](compensated-r500-input.json)は 4,800 要素、9,963 節点、8 受理ごとに保存する新規ジョブのもの。12 月 14 日 03:31 JST 時点では準備まで。先に [停止直前の増分での試験](../2026-12-13-slope-linear/WIDER.ja.md) で改善の有無を確かめる。全重力での初期釣合いと保持工程は未確認で、変位の 5% 判定は保留。

## 入力の再現

リポジトリのルートで、未使用の保存先を指定する。次の操作は準備と照合だけを行う。再ビルドでは実行ファイルのハッシュとジョブ識別子が変わることがある。

```powershell
$g = 'interim/2026-12-12-griffiths-levels'
$job = 'runs/griffiths-compensated-example'
$solver = 'target/release/soil-fem-3d.exe'
cargo build --release --locked --bin soil-fem-3d
python "$g/prepare_variant.py" compensated_r500 $job $solver "$job-input.json"
python "$g/audit_managed.py" $job --inputs-only
```

## 12 月 14 日 03:38 JST の判断

[幅 4 と 2 の試験](../2026-12-13-slope-linear/WIDER.ja.md) と [幅 1 の試験](../2026-12-13-slope-linear/LATE_SWITCH.ja.md) はいずれも GMRES の上限に達した。この入力の連続ジョブは準備済みの状態に保ち、実行を見送った。
