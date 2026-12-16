# C-02 増分 865 以降と Griffiths 斜面の原接続

[前回の結果](../2026-12-16-extension/README.ja.md)から継続。ローカルの `runs/SolidCraft-Advance-1217/index.html` で、C-02 の比較対象と斜面の載荷増分を切り替えられる。同じフォルダーの `verification.zip` に再検算用のデータを収録した。研究・検証用のベータ版であり、設計や施工の判断には使えない。

## C-02 の連続面検算

正負両方向で増分 **867** まで判定した。各行の相対力残差の上限は履歴分を含み、判定条件は 1 × 10⁻¹⁰ 未満。変位差は整数補正した候補とその近傍で釣り合う局所解との最大成分差の上限。1 pm は 10⁻¹² m。

| 増分・方向 | 履歴分の上限 | 残差上限 | 縮小率上限 | 変位差上限 (pm) |
|---|---:|---:|---:|---:|
| [865](../2026-12-12-contact-trace/contact-travel/fixed-865.json) 正 | 6.4707104 × 10⁻¹¹ | 8.9606563 × 10⁻¹¹ | 0.878490173 | 0.596898 |
| [865](../2026-12-12-contact-trace/contact-travel/fixed-865.json) 負 | 6.4711237 × 10⁻¹¹ | 8.9609011 × 10⁻¹¹ | 0.878491048 | 0.596917 |
| [866](../2026-12-12-contact-trace/contact-travel/fixed-866.json) 正 | 6.9261916 × 10⁻¹¹ | 9.5321930 × 10⁻¹¹ | 0.897202842 | 0.729545 |
| [866](../2026-12-12-contact-trace/contact-travel/fixed-866.json) 負 | 6.9266212 × 10⁻¹¹ | 9.5324522 × 10⁻¹¹ | 0.897202388 | 0.729567 |
| [867](../2026-12-12-contact-trace/contact-travel/fixed-867.json) 正 | 7.5229669 × 10⁻¹¹ | 8.7743404 × 10⁻¹¹ | 0.918235170 | 0.671090 |
| [867](../2026-12-12-contact-trace/contact-travel/fixed-867.json) 負 | 7.5234162 × 10⁻¹¹ | 8.7748941 × 10⁻¹¹ | 0.918235506 | 0.671127 |

- 以前と同じ整数・有理数による領域評価を用いた。865 では深さ 12 で上限が基準を超え、合否が決まらなかった。865、866 は深さ 13、867 は深さ 14 に進めた。どれも深さ 9 の予備積分との整合を確認する。積分の精度と計算時間を調整するための分割で、許容誤差は一定。
- 各面積分は補正した変位履歴と面の対応を含む入力、および積分結果の SHA-256 を照合する。各増分で 600 自由度を正負別々に検算する。変位補正量と解までの誤差の和は 1 nm 以下、縮小率上限は 1 未満。過去の補正、変位誤差、反力履歴を含めて評価する。
- 保証は固定した空間離散化と荷重履歴での局所解についてのもの。別の解の存在、空間離散化の誤差、保存された d6 解そのものの精度は保証しない。

### 滑り分布と符号付き積分

[比較結果](slip.json)には増分 830 からの滑り履歴に対する評価を収録した。**増分 864 の p8 負方向の分布差は 0.1091210〜0.1151549% で、基準の 0.1% を超えたまま**。増分 865〜867 では p8、d4、d5、d6 の全条件で両検査が基準内だった。表は正負のうち大きい上限。増分 867 までの履歴全体で対象領域と誤差幅を取り直しているため、865 や 866 で打ち切った検算とは上限の末尾が異なる。今回から、合格した項目についても二乗量の上下限から区間を再計算し、判定の食い違いを拒否する。

| 増分 | p8 分布 | p8 符号付き | d6 分布 | d6 符号付き |
|---|---:|---:|---:|---:|
| 865 | 0.0776937% | 0.0758038% | 0.0021057% | 0.0026300% |
| 866 | 0.0756477% | 0.0793011% | 0.0020226% | 0.0025578% |
| 867 | 0.0711558% | 0.0746368% | 0.0019962% | 0.0025238% |

### 次の増分

増分 868 については[履歴の伝播](../2026-12-12-contact-trace/contact-travel/transport-868.json)と[履歴に対する応答](../2026-12-12-contact-trace/contact-travel/feedback-868.json)まで検算した。履歴分の上限は正方向 8.1803877 × 10⁻¹¹、負方向 8.1808761 × 10⁻¹¹。符号を保った比較行列のスペクトル半径の上限は[正方向](preflight-868-plus.json) 0.928090369、[負方向](preflight-868-minus.json) 0.928090368。これは予備評価に限る。**868〜4156 の連続面の力残差は未確認**。次の検算は `fixed-867.json` の履歴から開始する。

## Griffiths 斜面

**元の要素接続で自重 99.9386323% まで収束した。全自重までは残り 0.0613677%**。前回の 99.9231127% から 0.0155196 ポイント前進した。平面ひずみ、6 節点三角形 6,400 要素、13,041 節点、3 点積分、非関連流れ則、F = 1.35、全自重 4,400 kN。節点座標、接続とその順序、拘束、荷重ベクトル、参照点は前回のデータと照合した。

1. [感度計算](sensitivity.py)では各増分ごとに応力更新の 4 列の微分を求める。前の応力の変化を右辺に入れて接線方程式を解き、増分変位の変化を計算する。全変位の変化はそれを累積して求める。応力更新と 2 積分点の履歴について中心差分で照合した。
2. [荷重列の調整](recipe.json)は、感度を取り始める前の増分数、1 始まりの増分番号と重み、倍率、初期値の作り方の順。重みと倍率を掛けて途中の目標荷重率に加える。初期値用に、元の全変位に各段の予測補正のみを加える `increment` と、予測補正の累積を加える `total` を区別する。今回の採用経路では `increment` を使った。変更した最初の増分以降は必ず元の応力更新で解き直した。
3. [終端の解法](sweep.py)では最終荷重率を未知数に加え、積分点 18,716 で降伏判定に使う試行応力の関数値を 10⁻⁷ kPa に指定して平衡点を探す。補助条件は予測にのみ使い、決めた荷重率で元の方程式を検算した。中間の試行は採用履歴に含めていない。
4. [確定記録](slope.json)は単調に増加する全 68 増分。最初の 61 増分を前回と共有する。Python と Rust で全履歴を照合し、最大相対残差 7.464e-10、反力差 1.957e-10 kN、応力差 1.557e-11 kPa。終端の最大変位は 14.45639 mm。全自重に達していないため、661 参照点での変位精度はまだ評価していない。
5. [終端の接線](tangent.json)では最後の増分開始時の応力を固定すると、荷重率 +10⁻⁸ の試行で要素 6,238 の 3 番目の積分点 (9.09896, 9.91667) m の接線が大きく変わった。要素と積分点の番号は 0 始まり。[局所ひずみを進めた補助計算](fold.json)の初回で荷重率が 0.9993475498 へ下がった。[全自重および 2 種類の小さな荷重増加](switch.json)は収束しなかった。この経路の折り返しだけから、物理的な限界荷重は判定できない。
6. [全自重の追加試行](fullcheck.json)では増分 62〜67 の各時点に戻り、残りを一度に載荷した。F = 1.35 の直接試行 6 件と、初期値を得るための補助試行 30 件はすべて未収束。補助試行は既存の応力履歴を変えない。

## 再検算

リポジトリ直下の PowerShell から実行する。Python、NumPy、SciPy、Rust を使用する。ZIP は `runs/advance-data` に展開する。[元の d6 と比較対象の全履歴](../2026-12-12-contact-trace/CONTINUATION.ja.md)は別途必要。出力フォルダーは未使用のものを選ぶ。

~~~powershell
$t = "interim/2026-12-17-advance"
$prev = "interim/2026-12-16-extension"
$a = "interim/2026-12-16-accuracy"
$c = "interim/2026-12-12-contact-trace"
$d = "interim/2026-12-16-convergence"
$v = "interim/2026-12-16-continued"
$r = "runs/advance-data"
$b = "runs/water/weekly"
$base = "$b/duffy-balanced6"
$env:OPENBLAS_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
python "$v/audit_contact.py" $base $r $r --first 865 --slip "$t/slip.json"
$out = "runs/recheck-advance"
New-Item -ItemType Directory -Path $out
foreach ($k in 865..868) {
    python "$c/sliding_transport.py" $base --history-only $k --check
    foreach ($s in "plus","minus") {
        python "$c/transport_response.py" $base $s "$out/fb$k$s.json" --step $k
        if ($k -le 867) {
            $depth = if ($k -lt 867) { 13 } else { 14 }
            python "$a/endpoint.py" $base $r "$out/ep$k$s.json" $s --step $k --depth $depth --moments $r
        }
    }
    python "$c/feedback_857.py" $out --step $k --check
    if ($k -le 867) { python "$a/join_endpoint.py" $out $r --step $k --check }
}
foreach ($s in "plus","minus") {
    python "$d/slip_space.py" $b $s "$out/cert$s.json" --last 867
    python "$prev/preflight.py" $base "$out/preflight-868-$s.json" 868 $s
}
~~~

`--moments` は保存した面積分と入力のハッシュを検証して再利用する。面積分そのものを再計算する場合は新しい出力先で `--moments $r` を外す。

[独立検算器の準備](../2026-12-16-continued/README.ja.md)を済ませ、以下を実行する。線形代数ライブラリや丸めの違いで収束経路が変わり得るため、再現時も接続、荷重率、反力、自由度残差を確認する。

~~~powershell
$lib = if ($env:CARGO_TARGET_DIR) { "$env:CARGO_TARGET_DIR/release" } else { "target/release" }
$exe = "$lib/plane-check.exe"
python "$v/verify_tri6.py" "$r/original.npz" $exe "$r/previous.npz" runs/verified-advance 61
python "$t/recalculate.py" "$r/previous.npz" $exe runs/reproduced-advance
python "$prev/diagnose.py" "$r/original.npz" "$out/tangent" --fixed
python "$prev/trace_fold.py" "$r/original.npz" "$out/fold.npz" --change --budget 300
python "$v/switch.py" "$r/original.npz" "$out/switch.json"
python "$t/strength_seed.py" "$r/original.npz" "$out/fullcheck.npz" 67 66 65 64 63 62 --budget 150
python -m unittest discover -s $t
python "$t/publish_advance.py" runs/review-advance $r "$r/previous.npz" "$r/original.npz" $r
~~~
