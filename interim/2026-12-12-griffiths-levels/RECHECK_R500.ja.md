# 再分割時の補正候補を再評価し、再始動を 500 にした斜面

12 月 14 日 00:02:41 JST 開始。[入力の照合記録](recheck-r500-input.json)　[対象とする計算設定](../../docs/STAGE_PROGRESS.ja.md)　[再始動 300 の比較元](RETAIN_R300.ja.md)

[変位保持あり・再始動 180 の停止点](RETAIN_R180.ja.md)で、最小幅の最初の線形求解は再始動 300 に延長しても 3,000 回で相対残差が 3.166×10⁻⁷ だった。[同じ確定状態で再始動を 500 に延長した試験](../2026-12-13-slope-linear/RETAINED_STALL.ja.md)では最初の線形求解を 877 反復で通過した。分割数が変化した後の補正では [再評価の区間試験](../2026-12-13-slope-linear/RECHECK.ja.md) で反復数が少なくなった。両方を併用して初期状態から全区間を解けるかを調べる。

- 4,800 要素、9,963 節点の同じ斜面で、再始動 300 の変位保持ありから設定を 2 か所変更する。再始動間隔は 500、`geostatic_recheck_step` は有効にした。実行ファイルも異なる。全体の所要時間や変位の差を単一の変更の効果とはしない。
- 変位予測と変位保持を使用。差分幅 10⁻⁹、材料分割、最小増分 1/4,096、力残差比 10⁻⁸、真の相対線形残差 10⁻¹⁰、GMRES 上限 3,000、Newton 補正上限 35 を維持する。他の計算から状態を取り込まない。
- 8 回の受理ごとに保存。変位と全点の材料履歴は同一荷重でのみ照合する。全重力と保持工程がともに完了した場合だけ元の 5% 基準で比較する。

~~~powershell
$g = 'interim/2026-12-12-griffiths-levels'
$job = 'runs/new-recheck-r500'
$sections = 'runs/new-recheck-r500-sections'
python "$g/prepare_variant.py" recheck_r500 $job $exe runs/new-recheck-r500.json
if ($LASTEXITCODE) { throw 'input' }
python "$g/audit_managed.py" $job --inputs-only
if ($LASTEXITCODE) { throw 'preflight' }
& $exe run-stages-job $job
~~~

`$exe` は補正候補の再評価に対応したソルバー。別の端末で上の `$job` と `$sections` を設定し、開始直後に次を実行すると指定荷重を初めて超えた保存世代を確保する。

~~~powershell
python scripts/slope_milestones.py $job $sections 25 43.8 47 50 52 60 64 70 75 80 85 90 94 95.875 96.484375 97.5 98.0712890625 99 99.75 --keep --watch 20
~~~

保存を伴う停止要求は `& $exe stop-stages-job $job`。記録処理だけを止める場合は `$sections` に空の `stop` ファイルを置く。

## 25% での場と 43.75% での反復数

[25% の最初の保存点](recheck-r500-pair-25.json) では再始動 300、500 とも Newton 補正の累計は 1。両側の全 9,963 節点の変位、129,600 点の応力、相当塑性ひずみ、復帰先が一致した。

[43.75% までの反復履歴と CSV](../2026-12-13-slope-linear/recheck-43/index.html) では、共通する受理荷重を選んで各区間の計算量を比較できる。橙色の丸は再分割後に残差の減少を確認して補正を使った箇所、三角は現在値を保持した箇所を示す。再評価を試みた総回数は進捗記録だけでは求められない。

|比較対象|受理 / 棄却|線形求解|GMRES 反復|変位保持|再評価した補正を使用|
|---|---:|---:|---:|---:|---:|
|再始動 500、再評価あり|14 / 0|27|7,390|5|4|
|再始動 300、再評価なし|14 / 0|32|8,818|10|対象外|

いずれも 43.75% を受理した時点までの値。次の 46.875% 以降の試行は含めない。反復数の減少率をそのまま時間短縮率とはみなせない。比較には `$base` に再始動 300 の変位保持ジョブを指定する。

~~~powershell
$l = 'interim/2026-12-13-slope-linear'
python scripts/slope_pair.py "$job/inputs/mesh.json" "$baseSections/generation-1" "$sections/generation-1" runs/new-pair-25.json
python "$l/paths.py" $job $base runs/new-recheck-compare --recheck --archive
~~~

`$baseSections` は再始動 300 の保存世代の保管先。比較ページの作成には両側に検証可能な保存点が必要。元の計算が進んだ後も作成時の進捗の範囲は圧縮履歴と一緒に残る。
