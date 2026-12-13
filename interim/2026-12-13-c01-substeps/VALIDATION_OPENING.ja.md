# C-01　開離量を 90% に変えて設定を固定したまま検査する

## 3 水準の検査結果

**[開離量 90% の結果](opening-90.json)も全体 22 / 22、工程別 154 / 154 が元の刻み収束の基準を満たした。** 2026 年 12 月 13 日 14:17 JST に完了。初期釣合いとせん断では 80% と試行列・全場が一致した。全試行の復元と独立釣合いも確認し、保存した生データからの再集計はバイト単位で一致した。

| 基本分割数 | 全試行 | 受理 | 1 工程の最大試行数 | 受理時の最大相対力残差 | 滑りの最大許容値比 | 散逸の最大許容値比 |
|---:|---:|---:|---:|---:|---:|---:|
| 256 | 3,524 | 3,082 | 980 | 9.783×10⁻¹¹ 未満 | 0.9951 | 0.7481 |
| 512 | 5,054 | 4,549 | 1,126 | 9.981×10⁻¹¹ 未満 | 0.9932 | 0.9121 |
| 1,024 | 8,601 | 8,001 | 1,521 | 9.846×10⁻¹¹ 未満 | 0.9989 | 0.9432 |

再接触の反力の水準差は 7.803 mN から 7.145 mN へ減り、方向余弦は 0.9891。復帰の累積塑性散逸の方向余弦は 0.9602 だった。反力の観測次数は 0.127、せん断の節点変位では 0.103 と低く、絶対誤差の保証はできない。[元の開離量での 2 経路](FIXED_TRANSFER.ja.md)も設定を変えずに調べる。

## 再接触する位置と反力差

[各経路の反力と接触状態の集計](opening-response.json)では、各工程の進捗を 256 等分し、開離量ごとに 3 水準で全 32 点の状態が一致した。開離量が違うと同じ進捗でも指定変位は異なる。反力の水準差はそれぞれの経路内で求めた。

| 開離量 | 最初の接触から全点接触までの標本番号 | 接触点数の推移 | 最初の接触を観測したときの目標係数 | 全点接触を観測したときの目標係数 |
|---|---|---|---:|---:|
| 80% | 231 〜 235 | 10 → 19 → 23 → 31 → 32 | 0.078125 | 0.065625 |
| 90% | 233 〜 237 | 3 → 10 → 20 → 24 → 32 | 0.080859375 | 0.066796875 |

表は標本で検出した時点を示す。標本間の正確な接触時刻は特定していない。90% では粗い側の反力差の二乗から細かい側を引いた値が、接触移行中に +1.88826 mN²、全点接触後に +7.94253 mN² となった。両区間で差の縮小に寄与している。再検査は `python "$d/opening_response.py" $results --check` で行う。

## 通常の実行ファイルで開離中に停止・再開する

**[本体での停止・再開の検査結果](opening-resume-256.json)**　2026 年 12 月 13 日 14:34 JST に照合。基本 256 分割で、開離工程の進捗 3.428708% で停止し、875 試行（790 受理）を新しいジョブへ引き継いだ。停止前の試行と最初の 2 工程の結果は所要時間を除き再開後も一致した。親の進捗 17,051 件と子の 59,121 件を照合し、親の保存ファイルと子の再開入力が同一であることも確認した。

初期状態から連続して解いた計測版と比べると、全 3,524 試行（3,082 受理、442 棄却）の共通の観測項目と全 7 工程末の 22 場、計 59,374 成分が一致した。計測版だけで収録する開閉区間の詳細は比較に含めていない。

入力は [256](ninety-cases/n256.json)、[512](ninety-cases/n512.json)、[1,024](ninety-cases/n1024.json) を保存した。次の例では 256 を選ぶ。PowerShell をリポジトリ直下で 2 つ開き、1 つ目で解析を開始する。ジョブの保存先には未使用の名前を使う。

```powershell
$d = 'interim/2026-12-13-c01-substeps'
$parent = 'runs/ninety-start'
cargo build --release --locked --bin soil-fem-3d
if ($LASTEXITCODE) { throw 'build' }
& 'target/release/soil-fem-3d.exe' prepare-durable-stages-job examples/joint-water-column-tet10-mesh.json examples/ground-joint-water-mc.json "$d/ninety-cases/n256.json" 256 $parent
if ($LASTEXITCODE) { throw 'prepare' }
& "$parent/solver/soil-fem-3d.exe" run-stages-job $parent
```

2 つ目で開離工程に入ったことを確認して停止する。次の受理まで処理が続く。強制終了はしない。

```powershell
$parent = 'runs/ninety-start'
$step = (Get-Content "$parent/status.json" -Raw | ConvertFrom-Json).last_progress
$step | Select-Object stage,progress
if ($step.stage -eq 'open' -and $step.progress -gt 0 -and $step.progress -lt 1) {
  & "$parent/solver/soil-fem-3d.exe" stop-stages-job $parent
}
```

1 つ目で終了コード 2 を確認し、別の保存先に再開する。

```powershell
$status = Get-Content "$parent/status.json" -Raw | ConvertFrom-Json
if ($status.state -ne 'checkpointed') { throw $status.state }
$child = 'runs/ninety-resume'
& "$parent/solver/soil-fem-3d.exe" prepare-stages-resume $parent $child
if ($LASTEXITCODE) { throw 'resume' }
& "$child/solver/soil-fem-3d.exe" run-stages-job $child
```

計測用データを保存した作業先 `$results` と今回と同じ本体実行ファイルがある場合、`python "$d/opening_resume.py" $results $parent $child "$results/own-restart.json"` で検査できる。開離工程の途中で停止したジョブを指定する。再検査時は同じ出力先に `--check` を付ける。停止のタイミングやジョブの識別子は実行ごとに変わる。

## 初期釣合いの間隙比

[間隙比の全履歴](volume-path-ninety.json)の 1,741,824 成分を変位と出力ひずみから別々に復元した。保存値と異なる成分は順に 20,283 個と 21,363 個で、いずれも差の最大は倍精度の隣り合う値の間隔だった。

80% と 90% に共通する初期釣合いで、間隙比の水準差の方向余弦が 0.08081 に留まる理由を[別に検査した](void-difference.json)。0.7 付近の保存値を引くと丸めの影響を受けやすい。各水準のひずみの対角和を t とし、2 水準 A、B の間隙比の差を `(1+e₀) exp(tB) expm1(tA−tB)` で評価した。差には 6 成分をまとめて加算する `math.fsum` を使った。

3 水準の計 248,832 成分を 60 桁の十進演算でも復元し、水準差の計算結果との絶対差は最大 2.47×10⁻³²。間隙比への丸め前に差を取ると方向余弦は 0.99756、観測次数は 1.013 になった。これは入力ひずみを固定した丸めの検査で、元の保存値による判定と観測次数 0.499 は変更していない。

## 事前に決めた条件と再現手順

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
if ($LASTEXITCODE) { throw 'audit' }
python "$d/volume_path.py" $results ninety "$results/volume-path-ninety.json"
if ($LASTEXITCODE) { throw 'volume' }
python "$d/void_difference.py" $results "$d/void-difference.json" --check
```
