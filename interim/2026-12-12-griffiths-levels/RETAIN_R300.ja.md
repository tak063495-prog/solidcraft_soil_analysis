# 変位保持の経路で GMRES の再始動を 300 に延ばす

2026 年 12 月 13 日 22:54 JST に計算を開始。[入力の照合記録](retain-r300-input.json)　[再始動 180 の比較対象](RETAIN_R180.ja.md)　[停止した 1 増分での事前比較](../2026-12-13-slope-linear/STALL.ja.md)

初期釣合いが 98.0712890625% で止まった経路の最後の増分は、GMRES の基底を長くすると元の反復上限内で受理できた。変位保持を使う経路でも同じ方法が有効か、初期状態から計算して確かめる。

- 比較対象は同じ実行ファイルと変位保持を使う `retain_r180`。ケース入力は `restart` の 180 を 300 に変更した箇所以外はバイト単位で一致。元の斜面 3 水準とは分けて扱う。
- 線形反復上限 3,000、相対線形残差 10⁻¹⁰、相対力残差 10⁻⁸、Newton 補正上限 35、差分幅 10⁻⁹、最小増分 1/4,096 と材料分割の条件を維持。停止したジョブから履歴を取り込まない。
- 8 回の受理ごとに保存する。共通の受理荷重で変位と積分点の状態、棄却を含む計算量を比較する。全重力と保持工程を完了した場合だけ独立に検査し、元の 5% 基準で判定する。途中の進行率は精度やプロジェクトの完成率を表さない。

## 再現手順

`$exe` に比較用の実行ファイルを指定し、出力には新しい場所を使う。

~~~powershell
$g = 'interim/2026-12-12-griffiths-levels'
$job = 'runs/new-retain-r300'
$sections = 'runs/new-retain-r300-sections'
python "$g/prepare_variant.py" retain_r300 $job $exe runs/new-retain-r300-input.json
if ($LASTEXITCODE) { throw 'input' }
python "$g/audit_managed.py" $job --inputs-only
if ($LASTEXITCODE) { throw 'preflight' }
& $exe run-stages-job $job
~~~

実行開始直後に別の端末で同じ変数を設定したうえで、保存を開始する。

~~~powershell
python scripts/slope_milestones.py $job $sections 25 43.8 47 50 52 60 64 70 75 80 85 90 94 95.875 96.484375 97.5 98.0712890625 99 99.75 --keep --watch 20
~~~

保存を止める場合は `$sections` に空ファイル `stop` を置く。計算を途中で止める場合は `& $exe stop-stages-job $job` を実行して保存を待つ。正常終了後は `python "$g/audit_managed.py" $job --output runs/new-r300-audit --solver $exe` で検査する。

## 初期釣合い 25% での比較

[第 1 世代で全点を照合した結果](retain-r300-pair-25.json) では両方とも受理 8、棄却 0、Newton 補正 1 回。再始動 180 に対する変位の相対差は 9.125×10⁻¹¹、有効応力は 6.482×10⁻¹¹ だった。相当塑性ひずみはどちらも全点でゼロで、相対差は定義できない。再始動 180 の保存先を `$base` として次のように比較できる。

~~~powershell
python scripts/slope_pair.py "$job/inputs/mesh.json" "$base/generation-1" "$sections/generation-1" runs/new-r300-pair.json
python scripts/slope_pair.py "$job/inputs/mesh.json" "$base/generation-1" "$sections/generation-1" runs/new-r300-pair.json --check
~~~
