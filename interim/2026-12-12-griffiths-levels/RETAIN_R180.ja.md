# 4,800 要素の斜面で材料の再分割時に変位を保持する

2026 年 12 月 13 日 21:43 JST に開始した独立試験。[入力と実行ファイルの照合記録](retain-r180-input.json)　[初期釣合い 25% の時点の全点比較](retain-r180-pair-25.json)

[一つの親状態からの比較](../2026-12-13-slope-linear/RETAIN.ja.md#現行の設定で同じ荷重を比較する)で、初期釣合いの分割変更時に変位を保持すると、同じ荷重増分で Newton 補正が 26 回から 8 回に減った。この処理をゼロから続けた場合も初期釣合いが進むか調べる。

## 先に決めた比較条件

- 元の地盤、メッシュ、初期状態と荷重を使う。[予測と再始動 180 を使った経路](SECANT_R180.ja.md)の入力との違いは `geostatic_retain_iterate` を有効にした点だけ。実行ファイルは e09966b5 の本体で、前の経路を開始した版にはない予測時の材料分割も含む。経路全体の比較には両方の変更が影響し得る。
- 差分幅 10⁻⁹、GMRES 再始動 180、上限 3,000、相対線形残差 10⁻¹⁰、Newton 補正上限 35、相対力残差 10⁻⁸、最小増分 1/4,096 を固定。Aitken 緩和は使わない。確定済みの履歴に未評価の候補変位を反映しない。
- 8 回受理するごとに保存。受理荷重が一致した保存点で節点変位と積分点の材料状態を比較する。棄却した反復を除いて計算量を評価しない。初期釣合いの後に全重力を維持する工程も解き、完了時だけ元の変位の 5% 判定を行う。未完時は判定を保留する。この試験は元の 3 水準とは別に扱う。

## 最初の共通保存点

第 1 世代の 25% で両経路とも受理 8 回、棄却なし、Newton 補正の合計は 1 回。9,963 節点の変位、129,600 積分点の有効応力、相当塑性ひずみと復帰先に差はなかった。この時点では塑性ひずみが全点でゼロなので、相対差は未定義。

## 初期釣合い 50% での Aitken 経路との比較

[要素別の差の分布](../2026-12-13-slope-section/retain-50.html)　[全点の集計と設定](../2026-12-13-slope-section/retain-50.json)

この荷重の保存点がある Aitken 緩和の第 7 世代と、変位を保持する今回の第 3 世代を比較した。受理・棄却はそれぞれ 56・5 回と 24・3 回。差分幅、GMRES 再始動、変位予測、分割変更の扱いが異なるため、変位保持だけの効果は分離できない。両方とも同じ 4,800 要素、同じ初期状態から始めた。

9,963 節点で変位差の二乗平均平方根は 0.001089 mm（基準の 0.0412%）。一方、129,600 積分点で相当塑性ひずみの差は 4.678 µε（13.74%）に達した。最大差は要素 2125 の点 57401 で、基準の 72.92 µε に対して今回は 133.13 µε。最終増分の復帰先は 922 点で異なる。変位差が小さくても、塑性域の局所的な差は残る。全重力での照査は引き続き保留する。

## 再現手順

実行ファイルを `$exe` に指定し、すべての出力に新しい場所を使う。

~~~powershell
$g = 'interim/2026-12-12-griffiths-levels'
$job = 'runs/new-retain-r180'
$sections = 'runs/new-retain-r180-sections'
python "$g/prepare_variant.py" retain_r180 $job $exe runs/new-retain-r180-input.json
if ($LASTEXITCODE) { throw 'input' }
& $exe run-stages-job $job
~~~

実行開始直後に別の端末で同じ変数を設定し、以下の記録を開始する。再検査時は同じ割合の末尾の `--keep --watch 30` を `--verify` に置き換える。記録と計算は別に停止できる。記録は `$sections` 直下に空ファイル `stop` を置く。計算は `& $exe stop-stages-job $job` で次の保存可能な時点に停止を依頼する。

~~~powershell
python "$g/audit_managed.py" $job --inputs-only
python scripts/slope_milestones.py $job $sections 25 43.8 47 52 60 64 70 75 80 85 90 94 95.875 96.484375 97.5 99 99.75 --keep --watch 30
~~~

比較元の第 1 世代の保存フォルダーを `$left` に指定する。計算が完了したら最後のコマンドで結果を照合する。

~~~powershell
python scripts/slope_pair.py "$job/inputs/mesh.json" $left "$sections/generation-1" runs/new-pair-25.json
python "$g/audit_managed.py" $job --output runs/new-retain-r180-audit --solver $exe
~~~

## 第 13 世代までの実測

[9 時点の断面](../2026-12-13-slope-section/retain-81/index.html) と [積分点の推移](../2026-12-13-slope-section/retain-81/peaks.csv) を保存した。81.25% で受理 104、棄却 3、相対力残差 4.2605×10⁻⁹。節点 9778 の変位量 7.29071 mm、積分点 59451 の相当塑性ひずみ 1,662.71 µε がこの時点の最大値。直近の区間で進行率あたりの増分が最大だった点は 58965。

[第 13 世代を直前の予測点から検査](retain-r180-strain-13.json) すると、最後の受理増分では 129,600 点すべてで必要な材料分割数が 1。最大ひずみ増分の L1 ノルムは 8.22933×10⁻⁵。全重力の判定は保留。

```powershell
python scripts/slope_combine.py "$job/inputs/mesh.json" runs/new-retain-81 $sections --through 13 --peaks
python scripts/slope_combine.py "$job/inputs/mesh.json" runs/new-retain-81 $sections --through 13 --peaks --check
python "$g/secant_strain.py" "$job/inputs/mesh.json" "$sections/generation-13" --job $job
```
