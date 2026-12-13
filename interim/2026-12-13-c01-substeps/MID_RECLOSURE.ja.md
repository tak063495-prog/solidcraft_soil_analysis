# C-01　再接触の分割下限を C と D の中間にする

[9 条件の比較と CSV](boundary-report.html)　[条件 I の集計と入力の識別値](mid-reclosure.json)　[開離量を変える追加検査](VALIDATION_OPENING.ja.md)

## 結果

**開離量 80% の条件 I で、7 工程 × 22 場の 154 項目すべてが元の刻み収束の判定を満たした。** 全 1,792 座標をまとめても 22 / 22。A〜H の未達を残し、条件 I を追加した。これは同じ開離量で分割下限を選んだ結果で、解析の絶対誤差や他の経路の精度は別に調べる必要がある。設定の既定値は変更していない。

| 基本分割数と入力 | 再接触の分割下限 | 全試行 | 受理 | 1 工程の最大試行数 | 受理時の最大相対力残差 |
|---|---:|---:|---:|---:|---:|
| [256](midpoint-cases/n256.json) | 12 | 3,568 | 3,100 | 980 | 9.952×10⁻¹¹ 未満 |
| [512](midpoint-cases/n512.json) | 24 | 5,059 | 4,548 | 1,126 | 9.931×10⁻¹¹ 未満 |
| [1,024](midpoint-cases/n1024.json) | 48 | 8,580 | 7,982 | 1,521 | 9.998×10⁻¹¹ 未満 |

2026 年 12 月 13 日 13:53 JST に 3 水準の計算が完了。保存した全試行と場を再集計したファイルもバイト単位で一致した。各水準で開離までの試行と場は D と一致し、滑りと散逸の最大許容値比はそれぞれ 0.9990、0.9535 未満。独立の力の再構成も元の基準内だった。[間隙比の照合](volume-path-midpoint.json)では 1,741,824 値を節点変位から、また保存ひずみから再構成した。どちらも最大差は binary64 で隣り合う値の間隔までだった。

再接触の反力で、N256 と N512 の差のノルムは 8.69073 mN、N512 と N1,024 の差は 7.44716 mN、方向余弦は 0.98821。D からの変化は全水準で 231 番目に初めて現れ、235 番目に全 32 点が接触した。[粗い側の差の二乗から細かい側を引いた値](reclosure-paths.json)は接触移行中に +0.93569 mN²、全点が接触してから +19.13277 mN² で、合計 +20.06847 mN²。復帰の累積塑性散逸でも方向余弦が 0.84458 になった。一方、せん断の節点変位の観測次数は約 0.103 と低い。精度を一律に保証する結果とはいえない。

## 事前に固定した条件

2026 年 12 月 13 日 13:32 JST に条件を設定した。開離量 80% で、C では再接触反力の水準差がわずかに増え、D では反力の差が明確に減った。一方、再接触後の累積塑性散逸は D で方向がそろわなかった。さらに分割を増やした G と、下限を固定した H はどちらも未達が増えた。

次は再接触の分割下限だけを変える比較の最後として、C と D の算術平均となる 3N/64 を用いる。N256、512、1,024 の順に 12、24、48。既定値の変更や既存の未達の置き換えは行わない。計算に用いた局所分割下限の違いによって全体の採用位置も変わる。数値結果の平均は取らない。

- 3 水準すべてを同じ実行ファイルで初期状態から計算する。D に対して初期釣合い、せん断、開離までの全試行と 22 場に変化がないことを確認する。
- 1 工程の試行上限 1,787、独立の力の再構成と滑り・散逸の許容値、7 工程 × 22 場と全 1,792 座標の評価を維持する。途中停止も記録する。
- 全件合格してもこの経路でパラメータを選んだ結果となる。異なる開離量での検証は別に行う。未達でも同じ方法で分割下限の探索を繰り返さず、反力の差が生じる時点と材料応答を調べる。

```powershell
$d = 'interim/2026-12-13-c01-substeps'
# $results は C、D の保存済みの計算を含む
foreach ($n in 1024,512,256) {
  python "$d/mid_reclosure.py" $results --level $n
  if ($LASTEXITCODE) { throw $n }
}
python "$d/mid_reclosure.py" $results --audit "$results/mid-reclosure.json"
python "$d/reclosure_paths.py" $results "$d/reclosure-paths.json" --check
python "$d/volume_path.py" $results midpoint "$results/volume-path-midpoint.json"
python -m unittest discover -s $d
```

## 本体のコマンドラインで条件 I を計算する

上の 3 つの入力ファイルを本体でも使える。次は N256 を 256 回受理するごとに保存しながら実行する例。新規の出力先を指定する。専用版の全座標の計測は上記のスクリプトで行う。

```powershell
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $true
$d = 'interim/2026-12-13-c01-substeps'
$job = 'runs/midpoint-256'
cargo build --release --locked --bin soil-fem-3d
& 'target/release/soil-fem-3d.exe' prepare-durable-stages-job examples/joint-water-column-tet10-mesh.json examples/ground-joint-water-mc.json "$d/midpoint-cases/n256.json" 256 $job
& "$job/solver/soil-fem-3d.exe" run-stages-job $job
```

中断するときは別の端末で同じ `$job` を指定し、`& "$job/solver/soil-fem-3d.exe" stop-stages-job $job` を実行する。停止を確認してから最後の `run-stages-job` の行で再開できる。
