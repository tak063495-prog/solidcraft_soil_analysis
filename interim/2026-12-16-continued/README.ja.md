# C-02 の増分 860 以降と Griffiths 斜面の元の要素接続

ローカルの `runs/SolidCraft-Continued-1216.zip` を展開し、`index.html` を開く。正負両方向の相対力残差の上限と、元の要素接続で採用した全増分の変位を確認できる。数値検証用のベータ版であり、設計・施工の判断には使えない。データ ZIP は別添の `runs/SolidCraft-Continued-1216-Data.zip`。Git から閲覧版を作るにはリポジトリ直下で `python interim/2026-12-16-continued/publish_continued.py runs/Review-Continued` を実行する。

## C-02

[前回の増分 859](../2026-12-16-accuracy/README.ja.md)から、正負両方向で整数補正済みの履歴を順に引き継いだ。相対力残差は誤差を含めて 1 × 10⁻¹⁰ 未満が条件。対象は固定した変位候補の近くで連続面のつり合いを満たす補正解で、履歴全体の唯一性や d6 の保存値自体の精度は保証しない。

| 増分 | 方向 | 履歴誤差の上限 | 相対力残差の上限 | 補正解との変位差上限 |
|---|---|---:|---:|---:|
| [860](../2026-12-12-contact-trace/contact-travel/fixed-860.json) | 正 | 6.0314892 × 10⁻¹¹ | 9.0319042 × 10⁻¹¹ | 0.812019 pm |
| 860 | 負 | 6.0318781 × 10⁻¹¹ | 9.0322932 × 10⁻¹¹ | 0.812048 pm |
| [861](../2026-12-12-contact-trace/contact-travel/fixed-861.json) | 正 | 6.8059998 × 10⁻¹¹ | 9.7135569 × 10⁻¹¹ | 1.161654 pm |
| 861 | 負 | 6.8064218 × 10⁻¹¹ | 9.7140537 × 10⁻¹¹ | 1.161700 pm |

履歴分は残差上限に含まれる。1 pm は 10⁻¹² m。増分 860 は最初の積分で正 1.57401778 × 10⁻¹⁰、負 1.57405064 × 10⁻¹⁰ となり、判定がつかなかった。誤差と計算量で区画を順位づけし、選択の割合を 19/20 に拡大した。691 区画のうち 556 区画を深さ 14〜19 で再積分した。両方向とも探索した領域は延べ 207,477,462 個。候補変位と判定基準は変えていない。

増分 861 に入る[接線力の履歴](../2026-12-12-contact-trace/contact-travel/transport-861.json)には、[変位の応答を考慮した上限](../2026-12-12-contact-trace/contact-travel/feedback-861.json)を使った。履歴分の上限を正方向で 8.6548063 × 10⁻¹¹ から 6.8059998 × 10⁻¹¹、負方向で 8.6553050 × 10⁻¹¹ から 6.8064218 × 10⁻¹¹ に縮めた。

増分 861 は 722 区画を最初から深さ 14〜19 で積分した。粗い予備計算を含め、各方向で延べ 251,662,382 領域を処理した。追加の選択細分に進む前に両方向で基準に入った。上限が大きい負方向では、残差上限と基準の差は 2.859463 × 10⁻¹² だった。

[滑りの空間分布と符号付き積分](slip.json)は、増分 830〜861 の履歴を p8、d4、d5、d6 の 4 条件と比較した。増分 861 での d6 の差の上限は正負とも空間分布で 5,710 ppb、符号付き積分で 7,005 ppb。増分 858〜861 は全条件で 1,000,000 ppb 未満。これより前の p8 の基準超過は記録に残した。

### 増分 862 は履歴分まで

[接線方向の上限と過去の寄与](../2026-12-12-contact-trace/contact-travel/transport-862.json)を計算する Python 整数演算だけを 829〜862 の 34 時点に拡張した。直前の 829〜861 の再計算が既存の証明と一致することを確認し、862 を加えた状態で角度と方向ごとの上限を計算し直した。増分ごとに上限を分けた段階では正 1.01120461 × 10⁻¹⁰、負 1.01126105 × 10⁻¹⁰ だった。[変位応答を含めて再評価](../2026-12-12-contact-trace/contact-travel/feedback-862.json)すると、正 **8.1144102 × 10⁻¹¹**、負 **8.1148908 × 10⁻¹¹** まで縮まった。

この値は過去の履歴の寄与だけで、増分 862 の力残差の上限ではない。力の積分器が扱う滑り更新は 32 回までで、862 は 33 回目に当たる。次の検算には積分器の対応範囲の拡張と、残り約 1.885 × 10⁻¹¹ に収まる当該増分の評価が必要になる。**862〜4156 は力残差の数値検算まで**で、連続面の厳密な判定は保留した。

### C-02 の再検算

[初期の d6 と比較用データ](../2026-12-12-contact-trace/CONTINUATION.ja.md)は従来のものを使う。データ ZIP に収録した `surface-*.npz` は[前回までの候補変位](../2026-12-16-completion/README.ja.md)の正負両方向の全区間である。増分 860 以降の方向別記録と比較結果も同梱した。容量の大きい d6 の元の全履歴は別途必要になる。

~~~powershell
$t = "interim/2026-12-16-continued"
$a = "interim/2026-12-16-accuracy"
$c = "interim/2026-12-12-contact-trace"
$d = "interim/2026-12-16-convergence"
$b = "runs/water/weekly"
$base = "$b/duffy-balanced6"
$r = "runs/continued-data"
python "$t/audit_contact.py" $base $r $r
python "$c/feedback_857.py" $r --step 861 --check
python "$c/feedback_857.py" $r --step 862 --check
~~~

`audit_contact.py` は元の d6 変位と候補変位をそれぞれ有理数に変換し、差を 10⁻¹⁸ m 単位で最近接偶数丸めして全 600 自由度の補正整数と照合する。拘束自由度、補正量の上限、方向別の検算記録、履歴のハッシュ、滑りの比較記録も確認する。積分そのものをやり直すときは次を使う。

~~~powershell
$out = "runs/continued-contact"
New-Item -ItemType Directory -Path $out
foreach ($k in 860,861) {
    $depth = if ($k -eq 860) { 13 } else { 14 }
    python "$c/sliding_transport.py" $base --history-only $k --check
    foreach ($side in "plus","minus") {
        python "$c/transport_response.py" $base $side "$out/fb$k$side.json" --step $k
    }
    python "$c/feedback_857.py" $out --step $k --check
    New-Item -ItemType Directory -Path "$out/cert$k"
    foreach ($side in "plus","minus") {
        python "$a/endpoint.py" $base $r "$out/ep$k$side.json" $side --workers 7 --step $k --depth $depth
        python "$d/slip_space.py" $b $side "$out/cert$k/cert$side.json" --last $k
    }
    python "$a/join_endpoint.py" $out $r --step $k --check
}
python "$c/sliding_transport.py" $base --history-only 862 --check
foreach ($side in "plus","minus") {
    python "$c/transport_response.py" $base $side "$out/fb862$side.json" --step 862
}
python "$c/feedback_857.py" $out --step 862 --check
python "$t/audit_contact.py" $base $r $out
python -m unittest discover -s $t
~~~

## Griffiths 斜面

[前回の解析条件](../2026-12-16-accuracy/SLOPE.ja.md)と同じ平面ひずみ、F = 1.35 固定、ダイレイタンシー角 0°、底面固定、左面水平拘束、全自重 4,400 kN を使った。元の 6 節点三角形 6,400 要素、13,041 節点、3 点積分を保持した。座標、要素の節点番号と順序、拘束、比較位置の番号、荷重ベクトルを以前の back60 と配列ごとに照合し、その組み合わせの SHA-256 を固定した。

| 解析経路 | 採用増分 | 到達自重 | 最大変位 |
|---|---:|---:|---:|
| 前回の back60 | 61 | 99.08447266% | — |
| 共通の履歴 | 60 | 98.88916016% | — |
| [今回の経路](slope.json) | 70 | **99.91617812%** | 14.367116 mm |

前回の 61 増分目を引き継がず、60 増分目から単調増加の別の載荷経路を計算した。最大刻みは 1/16。最初の 60 増分は[荷重列](prefix.json)だけを読み込んでゼロから再計算し、旧経路と変位、反復回数を含む進捗記録が一致した。

- 61 増分目の予測では直前の 4 区間の割線を使った。その後は直前の区間で変位を予測し、67 増分目までを確定した。
- 予測専用の経路から 68、69 増分目の荷重率をそれぞれ 0.000048 増やし、確定した 67 増分目の応力から再計算した。予測側の変位は初期値を作るためにだけ使用した。
- 最後の増分は 69 増分目の応力を保持した。試行解の接線剛性で自重増加に対する変位勾配を求め、次の試行荷重で Newton 反復した。各試行で同じ 69 増分目の応力から材料応答を計算し、最後の解だけを採用した。`slope.json` の `history` が確定した経路で、`predictor` と `trials` は反復用の情報である。
- Python と Rust で無載荷から全 70 増分の応力と残差を再計算した。Rust の最大自由度相対残差は 7.464 × 10⁻¹⁰ 未満、反力誤差は 1.957 × 10⁻¹⁰ kN 未満、応力の差は 1.495 × 10⁻¹¹ kPa 未満。採用基準はそれぞれ 10⁻⁹、10⁻⁶ kN、10⁻⁸ kPa 未満のまま。最終増分の Python の相対残差は 8.074 × 10⁻¹³ 未満だった。

全自重まで残る量は約 3.69 kN。**全荷重では未収束**のため、661 地点の参照変位との誤差や物理的な限界荷重はここから決められない。[次の増分の試行記録](switch.json)では、全自重、現在値 + 1/65536、現在値 + 1/16777216 のいずれも採用できなかった。前二つでは最終の線探索で接線行列が大きく変わった積分点が異なった。全自重では要素番号 6238、小さい方では 4489 だった（0 始まり）。この記録だけで停止原因を単一要素に限定することはできない。

積分則の感度も別途調べた。元の接続での[頂点と重心の 4 点積分](vert16.audit.json)と[対称 6 点積分](sym16.audit.json)の試行はそれぞれ自重 82.6172%、44.9219% で停止した。この 2 経路は 3 点積分の記録と分けている。

### 斜面の再計算

Python、NumPy、SciPy、Rust を使う。リポジトリ直下で次を実行する。出力先は新しいパスにする。Windows 以外で実行する場合は実行ファイル名を環境に合わせる。

~~~powershell
$t = "interim/2026-12-16-continued"
$d = "interim/2026-12-16-convergence"
$env:OPENBLAS_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
cargo build --release --locked --lib
$lib = if ($env:CARGO_TARGET_DIR) { "$env:CARGO_TARGET_DIR/release" } else { "target/release" }
$exe = "$lib/plane-check.exe"
rustc --edition 2024 "$d/replay.rs" -L "dependency=$lib/deps" --extern "soil_fem_3d=$lib/libsoil_fem_3d.rlib" -O -o $exe
python "$t/reproduce.py" runs/rebuild-original $exe
python "$t/switch.py" runs/rebuild-original/original.npz runs/switch-original.json
~~~

データ ZIP を `runs/continued-data` に展開した場合は、保存済みの 60 増分を `--prefix runs/continued-data/prefix.npz` で指定して続きから解ける。保存した解の検算だけを行う場合は次を使う。

~~~powershell
$r = "runs/continued-data"
python "$t/verify_tri6.py" "$r/original.npz" $exe "$r/prefix.npz" runs/check-original 60
~~~

数値線形代数ライブラリーや丸めの差が終盤の分岐に影響する可能性がある。同じ環境で再実行したときは、確定した経路のファイルの SHA-256 まで一致した。
