# C-01　新しい載荷経路での試行開始時の予測

[保存履歴を使った447件の再生](../2026-12-12-slip-forecast/README.ja.md)から進み、既存の採否や変位の着地点を与えず、新しい載荷経路を2本計算した。対象工程の3,027試行のうち、閉じた接触に対して2,500件の予測を出し、実際の受理2,371件・棄却129件をすべて識別した。**開離を含む527件は予測を保留し、このうち121件が棄却された。** これらを的中数に入れていない。

## 試行を始める前に得られる情報

12要素の湿潤柱と32接触点は従来と共通。変位指令と反転位置を変えた。初期釣合いの後、prime で上面変位の係数を −0.1 まで動かし、probe で次の終点へ動かした。初期釣合いと prime の基準幅は 1/16。比較と予測は probe だけを対象とした。

| 経路 | 係数1あたりの上面変位 (mm) | 終点係数 | prime 試行 | probe 試行 | 予測した受理 / 棄却 | 保留の受理 / 棄却 |
|---|---|---:|---:|---:|---:|---:|
| oblique | (18, 14, 12) | 0.04 | 45 | 1,251 | 1,180 / 71 | 0 / 0 |
| opening | (−14, 21, 12) | 0.1 | 93 | 1,776 | 1,191 / 58 | 406 / 121 |

[観測器](joint_pretrial_observer.rs)は、受理した時点でそのままの接触状態を保存する。各試行開始の通知で直前の確定状態、提案幅、弾性地盤の縮約行列と変位指令を[本体の予測器](../../src/joints_forecast.rs)へ渡す。平衡計算に入る前に予測した各成分・摩擦切替・親状態のハッシュまたは保留理由を出力し、バッファを空にする。棄却後の再試行でも親状態の同一性を検査した。履歴分割の判定には実際の累積塑性滑りを用いた。

- 基準幅 1/1024、最小幅 1/67108864、摩擦切替の除外幅 1/65536。滑りの成分予算は 9.5367431640625×10⁻¹¹ m、散逸の予算は 9.5367431640625×10⁻⁹ kPa·m。予算超過または切替を予測した場合を棄却の予測とする。
- [全件の集計](evidence/summary.json)と[斜め載荷の原票](evidence/oblique.jsonl.gz)・[開離を伴う原票](evidence/opening.jsonl.gz)を保存。予測した2,500件で予算超過点の集合と最初の切替点番号（該当なしも含む）は一致した。斜め載荷では滑り誤差の予測と実測の最大成分差が予算の19.14%に達し、切替座標の最大差は約 1.62×10⁻⁶ だった。別の条件での予算超過を必ず検出できる保証はない。
- 開離経路のうち、親に開離点があった524件と、予測中に閉じた状態を保てなかった3件で予測を保留した。実測でもこれら527件すべてで、二つの半区間を解いた終点に開離点があった。
- 各経路を観測器付きの実行例と通常版の CLI でそれぞれ最初から解いた。実行時間と実行ファイルのハッシュを除いた解析出力が一致した。入力を変更したのはこの2経路の試験のためで、元経路・別経路の場別判定は11/22と17/22のまま。

## 予測を使って幅を半減する試験

[隔離した実験版](experiment.py)では、切替を予測せずに予算超過を予測し、半減しても最小幅を保てる場合だけ、提案を半分にして再提案した。保留や切替予測なら元の幅を解く。全提案を同じ上限2,065件に課金し、採用する増分では必ず粗い終点・中点・細かい終点の平衡と履歴を計算した。実測済みの採否や切替座標を入力には使っていない。

| probe の経路 | 課金提案数 | 実際に平衡を解く試行数 | 受理 | 棄却 | 事前半減 |
|---|---:|---:|---:|---:|---:|
| oblique | 1,251 | 1,221 | 1,180 | 41 | 30 |
| opening | 1,776 | 1,758 | 1,597 | 161 | 18 |

[実測結果](evidence/proposal.json)では2経路で計48件の試行を平衡計算に入る前に半減した。全候補の進捗、親状態ハッシュ、予測成分、保留理由を元の観測と照合した。通常版が同じ親から棄却し同じ幅で再試行した48行だけを除き、実行時間・バイナリ識別子以外の出力は一致した。予測計算自体に費用がかかるため、経過時間の短縮は主張しない。通常版の刻み方・採否には組み込んでいない。

## 独立検査で分かった問題

[工程終端の検査](evidence/mechanics.json)で opening の3時点は力の再組立てと VTU の読戻しに合格した。oblique は完走したが、指定係数 0.04 に対し保存値が 0.04000000000000001 となり、独立監査が要求する完全一致に失敗した。−0.1 + (0.04 + 0.1) の丸めで再現する。元の判定は不合格として保存した。予測の照合結果と力学的な受入判定は別に扱う。

## 再現

保存ファイルの確認は `python interim/2026-12-13-closed-forecast/verify.py -v`。実解析の再現には本体の版 `846b73c5` のソースとこの試験フォルダーを使った構成、固定した検証依存関係、Rust ツールチェーンが必要。下の例はリポジトリ直下で動かす。新規ディレクトリを使用する。初回は通常版 CLI と観測器、続いて半減版をビルドする。

```powershell
$d = 'interim/2026-12-13-closed-forecast'
$w = 'runs/forecast-observation'
$u = 'runs/forecast-shorter'
$solver = 'target/release/soil-fem-3d.exe'
$observer = 'runs/observer-build/target/release/examples/joint_pretrial_observer.exe'
cargo build --release --locked --bin soil-fem-3d
python "$d/paths.py" $w
python "$d/experiment.py" runs/observer-build --inputs $w
foreach ($name in 'oblique','opening') {
  & $solver solve-stages examples/joint-water-column-tet10-mesh.json examples/ground-joint-water-mc.json "$w/$name/case.json" "$w/$name/control.json"
  if ($LASTEXITCODE) { throw $name }
}
python "$d/score.py" $w $observer $solver runs/forecast-score
python "$d/mechanics.py" runs/forecast-score/summary.json $w $solver runs/forecast-mechanics
python "$d/paths.py" $u
python "$d/experiment.py" runs/shorter-build --shorten --inputs $u
python "$d/proposal.py" runs/forecast-score/summary.json $w $u runs/shorter-build runs/forecast-score/proposal.json
```

`mechanics.py` は入力と結果の終端値が違うケースの `passed` を false として記録し、独立検査済みの印を発行しない。別環境での再実行では各ビルドのハッシュと実行時間が変わる。2回の計算を比較するときは同じ環境で採取した結果を使う。
