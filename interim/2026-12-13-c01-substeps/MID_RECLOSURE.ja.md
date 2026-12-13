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

[N256 の工程表・断面図・接触面・試行履歴を開く](midpoint-run.html)　[専用版との照合結果](midpoint-cli-256.json)

本体で 256 回受理するごとに自動保存し、全 7 工程の解析を完了した。開離の目標係数 0.8 は境界変位の指定で、開いた面積の割合とは異なる。開離工程末の最大変位量は 21.0092 mm で有効接触面の全点が開き、再接触工程末には最大変位量 0.5849 mm、全点が滑り状態に変わった。工程表で開離を選び、接触面に切り替えると 32 点の分布を確認できる。

全 3,568 試行の採否、進行位置、力残差、滑り・散逸の誤差と許容値、開離点の集合、次の提案増分などを専用版と照合した。専用版だけが出力する詳細な開閉区間の一覧は比較から除いた。全 7 工程末の 22 場、計 59,374 成分も一致した。本体の通常の出力で照合した場は工程末だけで、全 1,792 座標の判定には専用版の履歴を使っている。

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

中断するときは別の端末で同じ `$job` を指定し、`& "$job/solver/soil-fem-3d.exe" stop-stages-job $job` を実行する。次の受理時に保存される。実行側で終了コード 2、ジョブの状態が `checkpointed` と確認できた場合は、以下のように**新規のフォルダー**へ再開する。異常終了した場合は[定期保存からの復旧手順](../../docs/STAGE_PROGRESS.ja.md)を参照する。

```powershell
$next = 'runs/midpoint-256-next'
& "$job/solver/soil-fem-3d.exe" prepare-stages-resume $job $next
if ($LASTEXITCODE) { throw 'prepare-stages-resume' }
$job = $next
& "$job/solver/soil-fem-3d.exe" run-stages-job $job
```

正常に完了したジョブから、再計算せずに 4 画面を一つにまとめる。ここでは準備時と同じ本体の実行ファイルと、[解析用 Python 環境](../../docs/STAGE_EXAMPLES.ja.md)を使う。

```powershell
$out = 'runs/midpoint-review'
.\scripts\Invoke-Stages.ps1 -CompletedJob $job -OutputDirectory $out -StageReport
python scripts/stage_report.py $out "$out/report.html" --check
```

専用版の作業先 `$results` と [WetRefined で照合した実行ファイル](production-wet.json)が残っている場合、初期状態から連続して解いた元ジョブを `python "$d/midpoint_cli.py" $results $job 256` で照合できる。`--checkpoint` を付けると定期保存した分までの試行と完了済みの工程末を比較する。実行中に自動保存が切り替わった場合は再度照合する。再開先には親の保存ファイルが追加されるため、元ジョブ用の照合には使えない。
