# 元の差分幅で停止した増分への緩和係数の適用

2026 年 12 月 13 日 10:30 JST に条件設定。[元の 4,800 要素の停止直前の状態](../2026-12-12-griffiths-levels/trial/README.ja.md)では、中央差分幅 10⁻⁷ のままだと相対力残差が減り続けても 35 回の Newton 補正で 1.109×10⁻⁷ にとどまった。別の荷重経路の刻み幅や材料の分割変更で対処できるかはこの結果からは分からない。そこで、連続した補正ベクトルがほぼ同じ方向を向くときだけ、補正幅を大きくして評価する。

- 元の親状態 0.4716796875 と最小増分 1/4,096 を使う。目標は 0.471923828125。元の 10⁻⁷ の差分幅、相対力残差上限 10⁻⁸、相対線形残差上限 10⁻¹⁰、Newton 35 回、GMRES 3,000 回、ILU(0)、各補正の直線探索 16 回以内を維持する。計算先は別に作り、元の失敗記録は残す。
- 直前と今回の縮約自由度の補正を p、q とする。直前に等倍以上の幅 ω で補正を受け入れたとき、0.5 ≤ ‖q‖/‖p‖ < 0.995 かつ方向余弦が 0.95 以上なら、ベクトル Aitken 法で −ω p·(q−p) / ‖q−p‖² を計算する。上限を 8 とし、1 を超える場合にだけ追加候補とする。
- 既存の材料分割のまま評価でき、候補の力残差ノルムが現在値の (1 − 10⁻⁴ α) 倍を下回った場合のみ採用する。候補の評価も直線探索の回数に含める。適用できない場合は通常の等倍からの直線探索に戻る。今回の目的は 1 増分の収束の確認で、チェックポイントや再開データは出力しない。

## 比較結果

同一の親状態から、元の設定で停止した 1 増分を受理できた。[計算記録](aitken-evidence/h7.jsonl)と[比較表の元データ](aitken-evidence/summary.json)を残した。

| 設定 | Newton 補正 | GMRES 反復の合計 | 最終相対力残差 | 判定 |
|---|---:|---:|---:|---|
| 元の探索 | 35 | 15,996 | 1.10868×10⁻⁷ | 棄却 |
| Aitken 候補あり | 22 | 10,007 | 9.18081×10⁻⁹ | 受理 |

最初の採用は反復番号 5。それまでの Newton と線形解法の記録は実行時間を除いて一致した。10 回の提案すべてが既存の分割で評価でき、力残差の減少条件を満たした。最大材料分割数は 1、線形残差の最大値は 9.99635×10⁻¹¹ だった。元の 4,800 要素の全解析は未完了のままで、基準解に対する 5% の精度判定は未達。

## 記録を再検査する

リポジトリ直下から `python -m unittest discover -s interim/2026-12-13-slope-linear` を実行する。記録だけで係数、方向余弦、候補前後の力残差、親の識別値と受理後の状態を検査できる。隔離版のバイナリを再構築する場合は Git のコミット `89a49e89` とオフラインの Cargo 依存関係が必要。再試行には元の失敗時の結果と入力ファイルも使う。作業先は未作成のディレクトリを指定する。

```powershell
$d = 'interim/2026-12-13-slope-linear'
$w = 'runs/aitken-replay'
$origin = 'runs/water/griffiths/xy2-ny1'
python "$d/aitken.py" $w
python "$d/aitken.py" $w --run $origin
python "$d/aitken_audit.py" $w $origin runs/aitken-report
```

## ソルバーに組み込んだ設定の確認

[`geostatic_aitken` の使い方と制限](../../docs/STAGE_PROGRESS.ja.md)を参照。1 増分だけ比較するには次を実行する。上の例と同じ `$d` と `$origin` を使う。

```powershell
python "$d/aitken_live.py" runs/aitken-integrated $origin --retain runs/aitken-integrated-report
```

この比較にはコミット `0071e565` のソルバーと、元の確定状態から 1 増分だけ試す専用の入口を使う。元の入力の識別値と保存状態を確認した後に、入口で緩和係数の設定を有効にする。Newton 法のコードに計測用の変更は加えない。照合時は隔離版固有の係数の記録を除き、設定の有効化、バイナリの識別値と経過時間の違いだけを許す。

[組み込み版の照合結果](aitken-production/summary.json)では、Newton 22 回の力残差と各線形反復数、最大材料分割数、[判定までの全記録](aitken-production/h7.jsonl)が前述の比較条件で一致した。最終状態の SHA-256 も一致した。元の入力で停止した 1 増分について、専用の観測コードを外しても同じ結果を得られた。

## 最初から全経路を計算する

全経路では最初から緩和係数を有効にするため、途中の受理点や材料履歴は上記の比較と異なる可能性がある。実行前に既存の斜面ジョブと重複していないことを確かめる。入力を検査したうえで、元のケースから緩和係数の設定だけを変えた独立のジョブを作成する。自動保存は 8 受理ごと。

```powershell
$job = 'runs/xy2-h7-aitken'
$exe = 'target/release/soil-fem-3d.exe'
cargo build --release --locked --offline --bin soil-fem-3d
if ($LASTEXITCODE) { throw 'build' }
python "$d/aitken_job.py" $job $origin $exe
if ($LASTEXITCODE) { throw 'prepare' }
& "$job/solver/soil-fem-3d.exe" run-stages-job $job
```

別の端末で `python tools/inspect_stage_progress.py $job` を実行すると最新の受理点と保存点が分かる。停止は `& "$job/solver/soil-fem-3d.exe" stop-stages-job $job`。元の失敗記録は保持し、全経路の結果が得られるまで変位誤差と安全率の判定を保留する。
