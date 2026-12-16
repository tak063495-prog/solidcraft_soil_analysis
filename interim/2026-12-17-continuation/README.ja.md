# C-02 増分 868 以降と Griffiths 斜面の原接続

[前回の結果](../2026-12-17-advance/README.ja.md)から継続。ローカルの `runs/SolidCraft-Continuation-1217/index.html` で、C-02 の比較対象と斜面の載荷増分を切り替えられる。同じフォルダーの `verification.zip` に再検算用のデータを収録した。研究・検証用のベータ版であり、設計や施工の判断には使えない。

## C-02 の連続面検算

正負両方向で増分 **869** まで判定した。各行の相対力残差の上限は履歴分を含み、判定条件は 1 × 10⁻¹⁰ 未満。変位差は整数補正した候補とその近傍で釣り合う局所解との最大成分差の上限。1 pm は 10⁻¹² m。

| 増分・方向 | 履歴分の上限 | 残差上限 | 縮小率上限 | 変位差上限 (pm) |
|---|---:|---:|---:|---:|
| [868](../2026-12-12-contact-trace/contact-travel/fixed-868.json) 正 | 8.1803877 × 10⁻¹¹ | 9.5020931 × 10⁻¹¹ | 0.935644709 | 0.942106 |
| [868](../2026-12-12-contact-trace/contact-travel/fixed-868.json) 負 | 8.1808761 × 10⁻¹¹ | 9.5025828 × 10⁻¹¹ | 0.935645126 | 0.942157 |
| [869](../2026-12-12-contact-trace/contact-travel/fixed-869.json) 正 | 6.7625599 × 10⁻¹¹ | 7.6788507 × 10⁻¹¹ | 0.862637114 | 0.329860 |
| [869](../2026-12-12-contact-trace/contact-travel/fixed-869.json) 負 | 6.7629833 × 10⁻¹¹ | 7.6794369 × 10⁻¹¹ | 0.862637760 | 0.329879 |

- 連続面の分割深さは増分 868 で 14〜19、869 で 15〜20。深さ 9 の予備積分とも照合した。残差の許容値は維持した。
- 各面積分は補正した変位履歴と面の対応を含む入力、および積分結果の SHA-256 を照合する。各増分で 600 自由度を正負別々に検算する。変位補正量と解までの誤差の和は 1 nm 以下、縮小率上限は 1 未満。過去の補正、変位誤差、反力履歴を含めて評価する。
- 保証は固定した空間離散化と荷重履歴での局所解についてのもの。別の解の存在、空間離散化の誤差、保存された d6 解そのものの精度は保証しない。

### 滑り分布と符号付き積分

[比較結果](slip.json)には増分 830 からの滑り履歴に対する評価を収録した。**増分 864 の p8 負方向の分布差は 0.1091210〜0.1151549% で、基準の 0.1% を超えたまま**。増分 868〜869 では p8、d4、d5、d6 の全条件で両検査が基準内だった。表は正負のうち大きい上限。

判定が定まらない箇所を深さ 12 まで追加分割できるようにした。新たな超過はさらに深い分割で再確認する。保存した各段階の二乗量から区間を計算し直し、区間の食い違いや未確定のままの合格を防ぐ。

| 増分 | p8 分布 | p8 符号付き | d6 分布 | d6 符号付き |
|---|---:|---:|---:|---:|
| 868 | 0.0854453% | 0.0981962% | 0.0018931% | 0.0023850% |
| 869 | 0.0828241% | 0.0888189% | 0.0018266% | 0.0022872% |

増分 868 の p8 負方向の符号付き積分は、深さ 7 で 0.0816031〜0.1003644% と判定が定まらなかった。深さ 8 では 0.0862191〜0.0981962% に絞れた。増分 869 では同じ指標が深さ 7 で 0.0713640〜0.0888189% に入った。

### 履歴から持ち越す誤差

- [滑りの方向](../2026-12-12-contact-trace/sliding_transport.py)を増分ごとに囲い込む。固着が続いた領域では変位ベクトルを使う。滑った領域では前の摩擦円上のベクトルに今回の変位増分を加える。水平成分が正なら方向の傾きは両者の傾きの加重平均になる。圧力が正で減少し、接線変位の両成分が増加することを先に検査する。
- 圧力と変位の変化は同じ Bernstein 制御点で比を評価する。分母が正で、変化量のノルムは凸なので、各制御点の比の最大値で内部も覆える。従来の上限も残して小さい方を用いる。
- [同一の増分 868 の履歴](compare_sector.py)で、応答計算前の上限は[正方向](sector-868-plus.json)で 249629686 から 247692683、[負方向](sector-868-minus.json)で 249643204 から 247706090 に減った（単位 10⁻¹⁸）。この比較では保存済みの 868 の検算記録を変更していない。
- 増分 869 からは[力の応答](../2026-12-12-contact-trace/transport_response.py)でも、各入力点の力ベクトルが満たすノルム上限と、直交する 2 軸の成分上限を同時に適用する。円と長方形の交わりの上で線形関数の上限を整数で外向きに丸めて求める。

### 次の増分

増分 870 の[伝播](../2026-12-12-contact-trace/contact-travel/transport-870.json)と[履歴に対する応答](../2026-12-12-contact-trace/contact-travel/feedback-870.json)を評価した。履歴分の上限は正方向 7.0505198 × 10⁻¹¹、負方向 7.0509598 × 10⁻¹¹。事前検査での符号付き比較行列のスペクトル半径上限は[正方向](preflight-870-plus.json)・[負方向](preflight-870-minus.json)ともに 0.857740508。これは増分 870 の補正後の残差上限ではない。**増分 870〜4156 の連続面検算は未完了**。次回は `fixed-869.json` の履歴を使って 870 の面積分を計算する。

## Griffiths 斜面

**元の要素接続で自重 99.9454279% まで収束した。全自重までは残り 0.0545721%**。前回の 99.9386323% から 0.0067955 ポイント前進した。平面ひずみ、6 節点三角形 6,400 要素、13,041 節点、3 点積分、非関連流れ則、F = 1.35、全自重 4,400 kN。節点座標、接続とその順序、拘束、荷重ベクトル、参照点は前回のデータと照合した。

1. [随伴法](adjoint.py)で、過去の各荷重率を変えたときの終端の降伏条件への影響を計算した。非対称の接線行列を転置して後ろから解く。前回の履歴に対する[順方向の微分との比較](sensitivity.json)では、共通の 31 項目の最大絶対差が 4.13 × 10⁻¹¹ だった。
2. [荷重列の調整](steer.py)では順方向の微分を使い、終端での降伏関数の一次変化をゼロに保ったまま、各増分変位の相対変化と荷重刻みの相対変化の二乗和を最小化する。荷重刻みの項の重みは 0.1。[採用した 2 段階の調整](recipe.json)は増分 54 以降、次いで 63 以降を変えた。予測した増分変位の変化を累積して初期値をつくり、変更した最初の増分から解き直した。
3. [終端の解法](../2026-12-17-advance/sweep.py)では最終荷重率を未知数に加え、積分点 18,716 で降伏判定に使う試行応力の関数値を 10⁻⁷ kPa に指定して平衡点を探す。補助条件は予測にのみ使い、決めた荷重率で元の方程式を検算した。中間の試行は採用履歴に含めていない。最初の調整で 99.9438169%、2 回目で 99.9454279% に達した。
4. [確定記録](slope.json)は単調に増加する全 68 増分。最初の 53 増分を前回と共有する。Python と Rust で全履歴を照合し、最大相対残差 7.464e-10、反力差 1.957e-10 kN、応力差 1.501e-11 kPa。終端の最大変位は 14.45625 mm。全自重に達していないため、661 参照点での変位精度はまだ評価していない。
5. [終端の接線](tangent.json)では最後の増分開始時の応力を固定すると、荷重率 +10⁻⁸ の試行で要素 6,238 の 3 番目の積分点 (9.09896, 9.91667) m の接線が大きく変わった。要素と積分点の番号は 0 始まり。[局所ひずみを進めた補助計算](fold.json)の初回で荷重率が 0.9994052821 へ下がった。[全自重および 2 種類の小さな荷重増加](switch.json)は収束しなかった。この経路の折り返しだけから、物理的な限界荷重は判定できない。
6. [全自重の追加試行](fullcheck.json)では増分 62〜67 の各時点に戻り、残りを一度に載荷した。F = 1.35 の直接試行 6 件と、初期値を得るための補助試行 30 件はすべて未収束。補助試行は既存の応力履歴を変えない。

7. [複数増分の同時補正](window.py)では、途中の荷重率を未知数として、各増分の平衡と最終荷重率 1 を同時に満たす解を探した。増分 62 までの履歴を固定した試行では最終点の降伏条件も指定し、増分 60 までを固定した試行ではその条件を外した。[両方とも未収束](targets.json)で、試行値は採用履歴に含めていない。

## 再検算

リポジトリ直下の PowerShell から実行する。Python、NumPy、SciPy、Rust を使用する。ZIP は `runs/continuation-data` に展開する。[元の d6 と比較対象の全履歴](../2026-12-12-contact-trace/CONTINUATION.ja.md)は別途必要。出力フォルダーは未使用のものを選ぶ。

~~~powershell
$t = "interim/2026-12-17-continuation"
$prior = "interim/2026-12-17-advance"
$prev = "interim/2026-12-16-extension"
$a = "interim/2026-12-16-accuracy"
$c = "interim/2026-12-12-contact-trace"
$d = "interim/2026-12-16-convergence"
$v = "interim/2026-12-16-continued"
$r = "runs/continuation-data"
$b = "runs/water/weekly"
$base = "$b/duffy-balanced6"
$env:OPENBLAS_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
python "$v/audit_contact.py" $base $r $r --first 868 --slip "$t/slip.json"
$out = "runs/recheck-continuation"
New-Item -ItemType Directory -Path $out
foreach ($k in 868..870) {
    python "$c/sliding_transport.py" $base --history-only $k --check
    foreach ($s in "plus","minus") {
        python "$c/transport_response.py" $base $s "$out/fb$k$s.json" --step $k
        if ($k -le 869) {
            $depth = if ($k -lt 869) { 14 } else { 15 }
            python "$a/endpoint.py" $base $r "$out/ep$k$s.json" $s --step $k --depth $depth --moments $r
        }
    }
    python "$c/feedback_857.py" $out --step $k --check
    if ($k -le 869) { python "$a/join_endpoint.py" $out $r --step $k --check }
}
foreach ($s in "plus","minus") {
    python "$d/slip_space.py" $b $s "$out/cert$s.json" --last 869
    python "$t/compare_sector.py" $base 868 $s "$out/sector-868-$s.json"
    python "$prev/preflight.py" $base "$out/preflight-870-$s.json" 870 $s
}
~~~

`--moments` は保存した面積分と入力のハッシュを検証して再利用する。面積分そのものを再計算する場合は新しい出力先で `--moments $r` を外す。

[独立検算器の準備](../2026-12-16-continued/README.ja.md)を済ませ、以下を実行する。線形代数ライブラリや丸めの違いで収束経路が変わり得るため、再現時も接続、荷重率、反力、自由度残差を確認する。

~~~powershell
$lib = if ($env:CARGO_TARGET_DIR) { "$env:CARGO_TARGET_DIR/release" } else { "target/release" }
$exe = "$lib/plane-check.exe"
python "$v/verify_tri6.py" "$r/original.npz" $exe "$r/previous.npz" runs/verified-continuation 53
python "$prior/recalculate.py" "$r/previous.npz" $exe runs/reproduced-continuation --previous-dir $prior --recipe "$t/recipe.json"
python "$prior/sensitivity.py" "$r/previous.npz" "$out/initial.npz" --keep 36
python "$t/adjoint.py" "$r/previous.npz" --forward "$out/initial.npz" --out "$out/sensitivity.json"
python "$t/targets.py" "$r/original.npz" "$out/targets.json"
python "$prev/diagnose.py" "$r/original.npz" "$out/tangent" --fixed
python "$prev/trace_fold.py" "$r/original.npz" "$out/fold.npz" --change --budget 300
python "$v/switch.py" "$r/original.npz" "$out/switch.json"
python "$prior/strength_seed.py" "$r/original.npz" "$out/fullcheck.npz" 67 66 65 64 63 62 --budget 155
python -m unittest discover -s $t
python "$t/publish_continuation.py" runs/review-continuation $r "$r/previous.npz" "$r/original.npz" $r
~~~
