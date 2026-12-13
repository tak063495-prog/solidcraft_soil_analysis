# 3 回目の再始動から ILUT を使う試験

2026 年 12 月 14 日 00:51 JST に条件を固定した。[変位保持ありの停止](RETAINED_STALL.ja.md)では再始動 300 の ILU(0) で最初の線形方程式を解けず、最初から ILUT を使うと 1 増分を受理できた。一方、初期の荷重での [ILUT の試行](README.ja.md)では、因子を作る時間を含めると ILU(0) の方が速かった。

## どこで切り替えるか

[再始動 300 で変位を保持する経路](../2026-12-12-griffiths-levels/RETAIN_R300.ja.md)の第 18 世代（96.875%）までの線形求解を調べた。棄却した試行の中で解けた線形方程式も含め、90.625% までが 598 回、以後 96.875% までが 169 回。反復数の最大値はそれぞれ 851 と 770 だった。最初の 3 周（900 反復）は従来の ILU(0) を維持し、次の周に入る直前に切り替える。この選択は当該経路の初期区間で不要な切り替えを避けることを意図した。他のメッシュでの最適性は分からない。

## 比較する状態

- 変位保持ありの親で 4,016/4,096 から 4,017/4,096 まで。比較対象は [同じ親で最初から ILUT を用いた試行](retained-stall-evidence/summary.json)。
- 変位保持なしの別の親で 4,017/4,096 から 4,018/4,096 まで。比較対象は [同じ親で再始動 300 の ILU(0) を用いた試行](stall-evidence/summary.json)。この親は変位保持ありの試行結果からは作らない。

両方とも元の失敗状態から最後の棄却記録だけをメモリ上で取り除き、同じ最小幅で 1 増分だけ調べる。途中保存やジョブは書き換えない。元の失敗時の入力と実行ファイル、進捗を照合し、因子の切り替えには [開発版の設定例](../../docs/GMRES_ILUT.ja.md)をそのまま使う。

ILUT のしきい値は 0.001、保持上限は各三角側 200。1 回の線形求解で切り替え前後を合わせて GMRES 3,000 反復まで。真の相対線形残差 10⁻¹⁰、相対力残差 10⁻⁸、Newton 上限 35、接線摂動 10⁻⁹、最小増分 1/4,096 を維持する。増分を受理した場合は全節点の変位と積分点の全材料状態を照合する。全重力での精度判定とは別の数値試験である。

## 記録結果

[試行結果と全点の照合](switch-evidence/summary.json)　[ビルドと入力の識別値](switch-evidence/build.json)　[変位保持ありの記録](switch-evidence/retained.jsonl.gz)　[変位保持なしの記録](switch-evidence/previous.jsonl.gz)

|出発点|受理した増分|切り替えた求解 / 全求解|合計 GMRES|最大真残差比|終点の力残差比|
|---|---|---:|---:|---:|---:|
|変位保持あり|4,016 → 4,017|7 / 10|9,471|9.914×10⁻¹¹|2.545×10⁻¹⁰|
|変位保持なし|4,017 → 4,018|3 / 3|2,863|6.816×10⁻¹¹|2.394×10⁻⁹|

どちらも独立した 1 増分で受理した。前者の最初の求解は 1,237 反復、最後の 3 求解は 801・833・873 反復で切り替えを使わなかった。試験の報告作業領域は最大 206,076,264 バイト。変位保持ありの場合、最初から ILUT を使った 1,196 反復に比べ多くの反復を必要とした。変位保持なしの場合は再始動 300 の ILU(0) の 3,620 反復から減少した。経路全体の高速化は確認できていない。

比較対象との変位・有効応力・相当塑性ひずみの相対ノルム差はどちらも 1.29×10⁻¹⁴ 以下。復帰先の相違は両方とも 129,600 点中 0 点。元の 5% 判定は未達のまま。

## 再検査

ソルバーのリビジョンは `0cf2d1a8`。元の失敗ジョブと、上の比較対象で全点の状態を保存した試行ディレクトリを指定する。作業先に空の `stop` ファイルを置くと、試行間または受理時に停止を要求できる。圧縮済み履歴と集計のみの検査には最後のコマンドを使える。

~~~powershell
$l = "interim/2026-12-13-slope-linear"
$work = "runs/new-switch-probe"
$out = "runs/new-switch-evidence"
python "$l/switch.py" $work $retained $previous
python "$l/switch_audit.py" $work $retained $previous $ilut $long $out
python "$l/switch_audit.py" $work $retained $previous $ilut $long $out --check
python -m unittest discover -s $l -p test_switch.py
~~~

`$retained` は変位保持あり、`$previous` はなしの再始動 180 の停止ジョブ。`$ilut` は `ilut-fields.json` を含む変位保持ありの比較先、`$long` は `long-fields.json` を含む変位保持なしの比較先。

## 初期状態から試す入力を作成する場合

[4,800 要素の入力照合記録](../2026-12-12-griffiths-levels/switch-r300-input.json)は計算前のもの。初期釣合いを始めるには新しい場所で以下を実行し、照合が通った場合に限って [保存と監視の手順](../2026-12-12-griffiths-levels/RECHECK_R500.ja.md)に進む。途中保存は 8 受理ごとで、条件の異なるジョブの途中保存は引き継がない。

~~~powershell
$g = "interim/2026-12-12-griffiths-levels"
python "$g/prepare_variant.py" switch_r300 $job $exe runs/new-switch-input.json
if ($LASTEXITCODE) { throw "input" }
python "$g/audit_managed.py" $job --inputs-only
~~~

## 初期状態からの連続計算

12 月 14 日 01:19 JST に[再始動 300 の計算](../2026-12-12-griffiths-levels/RETAIN_R300.ja.md)も 4,016/4,096 で停止した。01:20 JST から、切り替えありの条件で初期状態から解き直している。[入力の識別値](../2026-12-12-griffiths-levels/switch-r300-input.json)を確認した。前のジョブの途中保存は流用していない。

[重力 25% での比較](../2026-12-12-griffiths-levels/switch-r300-pair-25.json)では、両者とも 8 受理、棄却なし、Newton 補正 1 回。変位と応力の差はゼロで、全 129,600 点の復帰先が一致した。両方の相当塑性ひずみがゼロなので、相対差は未定義。進捗 197 件、14 受理時点で完了した線形求解 75 回のうち、切り替えは 0 回だった。[進捗画面での確認方法](../../docs/STAGE_PROGRESS.ja.md)を参照。

[重力 46.875% の第 2 世代](../2026-12-12-griffiths-levels/switch-r300-pair-46875.json)も、変位・応力・相当塑性ひずみの差はゼロで、復帰先も一致した。受理 16 回、棄却 1 回、受理した Newton 補正は 52 回。両側の進捗記録の先頭から 16 回目の受理までの 225 件について、求解時間を除いた `progress` の全項目が一致した。棄却された試行中の求解を含む 87 回すべてが ILU(0) のみで完了。合計 29,183 反復、最大 450 反復で、切り替えを予定した 900 反復に達していない。

## 保存直後の再計算を省いた経路の第 8 世代

[定期保存の修正](LIVE.ja.md)後の新しい計算と、切り替えなしの再始動 300 の[重力 65.625% の場](../2026-12-12-griffiths-levels/switch-live-pair-65625.json)を照合した。両側とも 64 受理、3 棄却。9,963 節点の変位、129,600 積分点の有効応力、相当塑性ひずみ、復帰先が一致した。

[64 受理までの進捗](live-64.json)は求解時間を除く 853 件が一致し、線形求解 327 回、GMRES 計 109,469 反復、最大 601 反復だった。切り替え条件の 900 反復に達していない。ここまでの一致から ILUT に切り替えた後の挙動は判断できない。

~~~powershell
$l = 'interim/2026-12-13-slope-linear'
$g = 'interim/2026-12-12-griffiths-levels'
python "$l/live_prefix.py" $retainJob $newJob 64 "$l/live-64.json" --no-switch-baseline --check
python scripts/slope_pair.py "$newJob/inputs/mesh.json" "$retainSections/generation-8" "$newSections/generation-8" "$g/switch-live-pair-65625.json" --check
~~~

切り替えなしを比較元とする場合は、2 個の ILUT 設定だけを除外して入力を照合する。元の履歴と異なる試行が生じた後の比較では、この一致検査を使わない。
