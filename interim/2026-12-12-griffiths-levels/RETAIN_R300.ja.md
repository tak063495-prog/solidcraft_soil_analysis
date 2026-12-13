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

## 共通の受理荷重 43.75% と直後の棄却

[区間別の反復と残差を開く](../2026-12-13-slope-linear/restart-43/index.html)。初期状態から 43.75% まで双方とも 14 回受理、棄却なし、線形求解 32 回、再分割時の変位保持は 10 回。GMRES は再始動 180 の 12,036 反復に対し、300 で 8,818 反復だった。次の 46.875% はともに Newton 補正 35 回で棄却された。棄却に使った GMRES 反復はそれぞれ 18,744 と 14,337 で、43.75% までの数字には含まれない。再始動間隔で作業量とメモリ使用量が変わるため、反復数だけで時間短縮は判定できない。

両方で最初の保存が完了したら、`$baseJob` に再始動 180 の変位保持ジョブを指定する。開始と終了の受理荷重を選ぶと、両方がその荷重に到達するまでの計算量を比較できる。CSV は両経路の保持・復帰回数も収録する。

~~~powershell
$l = 'interim/2026-12-13-slope-linear'
python "$l/paths.py" $job $baseJob runs/new-restart-view.html --restart --verify-recovery
python "$l/paths.py" $job $baseJob runs/new-restart-traces --restart --archive
~~~

## 塑性ひずみが生じた後の共通保存点

同じ変位保持を使った再始動 180 と 300 について、9,963 節点と 129,600 積分点を比較した。差は再始動 180 の二乗平均平方根を分母にとった比で、応力とひずみには積分重みを使う。

|初期釣合い|受理した Newton 補正の累計（両方）|変位の相対差|有効応力の相対差|相当塑性ひずみの相対差|復帰先の不一致|
|---|---:|---:|---:|---:|---:|
|[46.875%](retain-r300-pair-46875.json)|52|2.739×10⁻¹⁶|4.423×10⁻¹⁵|7.489×10⁻¹⁴|0|
|[50%](retain-r300-pair-50.json)|89|2.567×10⁻¹⁶|4.779×10⁻¹⁵|6.702×10⁻¹⁴|0|
|[62.5%](retain-r300-pair-625.json)|222|2.809×10⁻¹⁶|6.107×10⁻¹⁵|3.872×10⁻¹⁴|0|
|[75%](retain-r300-pair-75.json)|328|4.937×10⁻¹⁶|6.544×10⁻¹⁵|3.344×10⁻¹⁴|0|
|[81.25%](retain-r300-pair-8125.json)|392|6.110×10⁻¹⁶|6.874×10⁻¹⁵|4.884×10⁻¹⁴|0|
|[87.5%](retain-r300-pair-875.json)|473|1.923×10⁻¹⁵|8.016×10⁻¹⁵|1.051×10⁻¹³|0|
|[90.625%](retain-r300-pair-90625.json)|523|1.774×10⁻¹⁵|8.064×10⁻¹⁵|9.512×10⁻¹⁴|0|

最初の保存点と同じ手順で両側の `generation-1` をそれぞれ第 2、3、7、11、13、15、16 世代に置き換え、ファイル名を変えて再検査した。初回の 46.875% は両方で棄却されたが、幅を縮めた後に同じ荷重に到達した。ここまでの差はごく小さく、全重力時の変位精度は引き続き未判定。
