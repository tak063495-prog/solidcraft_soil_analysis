# C-02 の増分 862 以降と Griffiths 斜面の原接続

ローカルの `runs/SolidCraft-Extension-1216/index.html` で確認できる。隣の `verification.zip` に変位、荷重列、積分結果、検算記録を収めた。数値検証用ベータ版の記録であり、設計・施工の判断には使えない。

## C-02

[増分 861 までの記録](../2026-12-16-continued/README.ja.md)に続き、正負両方向で増分 **864** まで連続面の相対力残差を検算した。相対力残差の上限は 1 × 10⁻¹⁰ 未満が条件。各行の残差上限は履歴誤差を含む。変位差は整数補正した変位候補から、その近くで釣り合う解までの最大成分の上限。1 pm は 10⁻¹² m。

| 増分・方向 | 履歴分の上限 | 残差上限 | 縮小率上限 | 変位差上限 (pm) | 包含確認の反復数 |
|---|---:|---:|---:|---:|---:|
| [862](../2026-12-12-contact-trace/contact-travel/fixed-862.json) 正 | 8.1144102 × 10⁻¹¹ | 8.6120239 × 10⁻¹¹ | 0.964262859 | 1.577592 | 516 |
| [862](../2026-12-12-contact-trace/contact-travel/fixed-862.json) 負 | 8.1148908 × 10⁻¹¹ | 8.6125192 × 10⁻¹¹ | 0.964262739 | 1.577672 | 513 |
| [863](../2026-12-12-contact-trace/contact-travel/fixed-863.json) 正 | 6.8033413 × 10⁻¹¹ | 7.3388015 × 10⁻¹¹ | 0.991423542 | 5.728137 | 2153 |
| [863](../2026-12-12-contact-trace/contact-travel/fixed-863.json) 負 | 6.8037679 × 10⁻¹¹ | 7.3390935 × 10⁻¹¹ | 0.991423574 | 5.728457 | 2158 |
| [864](../2026-12-12-contact-trace/contact-travel/fixed-864.json) 正 | 6.2095813 × 10⁻¹¹ | 6.7886379 × 10⁻¹¹ | 0.862143113 | 0.292658 | 140 |
| [864](../2026-12-12-contact-trace/contact-travel/fixed-864.json) 負 | 6.2099807 × 10⁻¹¹ | 6.7890044 × 10⁻¹¹ | 0.862143538 | 0.292674 | 134 |

保証の対象はこの空間離散化、荷重履歴、変位候補の近傍に限る。保存された d6 の変位自体や、他の分岐を含む大域的な一意性、メッシュの離散化誤差は保証しない。**865〜4156** は従来の数値検算までで、連続面の力残差を厳密に判定していない。

[滑り場の比較](slip.json)では増分 830 からの履歴を p8、d4、d5、d6 と照合した。増分 858〜863 は全条件で基準の 1,000,000 ppb 以下。**864 の p8 負方向は空間分布の差が 0.1091210〜0.1151549% で、基準の 0.1% を超過**した。深さ 7 と 9 で確認し、両方の記録を保存した。p8 負方向の符号付き積分は 0.0829991〜0.0929785% で基準内。864 の p8 正方向と d4、d5、d6 の両方向は両検査で基準内。増分 864 の d6 の上限は両方向の最大でそれぞれ 21,114 ppb と 26,709 ppb。それ以前に p8 で基準を超えた増分も記録に残した。

### 変えた計算と確認方法

1. **履歴と面積分**　増分 862 で滑り更新が 33 回に達した。入力検査は 32 回ずつ行い、最大 64 回の連続した履歴を一つの計算として積分する。旧積分器の 32 回制限とソースのハッシュを保持した。候補の自由度 600 成分は、元の浮動小数点値を有理数に戻し、差を 10⁻¹⁸ m 単位で最近接偶数丸めして照合した。
2. **4 次多項式による局所評価**　[積分器](smooth.rs.inc)では、試行ベクトルを w、圧縮量を p、摩擦円の半径を R = 3p/2 とする。15 点の補間で戻り値の候補 z を作る。8 次 Bernstein 係数がすべて非負となることから 4|w|² ≥ 9p² を確認する。w と z の成分が非負の範囲では、射影誤差を ||z|−R| + 2|w×z|/|w| で抑えられる。二乗ノルムの差と外積を整数の積係数で囲み、前の滑り誤差と丸め代を加える。条件を満たさない領域は従来の角度評価と細分割に戻す。補間点だけの一致では採用しない。
3. **履歴の伝播**　[増分 863](../2026-12-12-contact-trace/contact-travel/feedback-863.json)から、固定直交軸 (15, 8)/17 と (−8, 15)/17 への応答も計算した。各軸の最初の誤差は元のノルム上限で囲み、その後は半径方向と直交方向の利得を分け、成分ごとに上限を更新する。正方向の履歴誤差は従来の 1.03166582 × 10⁻¹⁰ から 6.8033413 × 10⁻¹¹ になった。現在増分の利得では、互いに直交する成分の二乗和を各制御点で上向きに丸めてから積分する。
4. **符号を保った積分**　[増分 864 の事前検査](preflight-plus.json)では非負の比較行列のスペクトル半径が 1.025843223 以上になり、軸別評価だけでも 1 を超えた。そこで [654 区画](../2026-12-12-contact-trace/signed_response.py)で滑りを保証し、半径方向の応答を有理数の中心と誤差に分けた。既に滑っていれば正の接線増分と半径の減少で滑りが続く。直前まで固着なら、接線変位の下限が摩擦円を超えることを確認する。中心は符号付きの形状関数で積分してから行列ノルムを上から抑え、方向のずれ、応答の丸め、直交方向は絶対値で加算する。残りの区画は従来の上限を使う。[負方向の検査](preflight-minus.json)にも同じ条件を適用した。正の整数ベクトル v に対する (Mv)ᵢ/vᵢ の最大値を上に丸めると、改善後は両方向とも 0.846285493 以下となった。これは比較行列の評価で、個別の誤差上限を含めた表の縮小率とは異なる。増分 861〜863 で発生した誤差の寄与もこの評価で絞ると、864 の正方向の履歴分は 1.00728895 × 10⁻¹⁰ から 6.2095813 × 10⁻¹¹ に下がった。
5. **合否**　領域包含の整数反復は上限を 300 回から 3,000 回へ拡張した。各成分で包含を満たし、縮小率上限が 1 未満、補正量と補正後の誤差上限の合計が 1 nm 以下となることを必要とする。反復上限への到達は不合格のまま。深さ 9 の予備積分との重なり、深さ 15〜20 の面積分、基準未満の力残差を正負両方向で検査してから、記録の SHA-256 を次の増分に渡す。

### 次の増分 865

[履歴の評価](../2026-12-12-contact-trace/contact-travel/transport-865.json)と[応答を含めた再評価](../2026-12-12-contact-trace/contact-travel/feedback-865.json)を実行した。履歴分の上限は正方向 6.4707104 × 10⁻¹¹、負方向 6.4711237 × 10⁻¹¹。[正方向](preflight-865-plus.json)と[負方向](preflight-865-minus.json)の比較行列は、符号を保った評価でスペクトル半径の上限が 0.865709171。増分 865 自体の面積分、残差、領域包含は未確認。次は 865 の候補変位のハッシュを登録し、増分 864 の確定記録から再開する。

### 再計算

Python、NumPy、SciPy、Rust を使用する。PowerShell でリポジトリ直下から実行する。データ ZIP は `runs/extension-data` に展開する。[元の d6 全履歴と比較用データ](../2026-12-12-contact-trace/CONTINUATION.ja.md)は別途必要となる。

~~~powershell
$t = "interim/2026-12-16-extension"
$prev = "interim/2026-12-16-continued"
$a = "interim/2026-12-16-accuracy"
$c = "interim/2026-12-12-contact-trace"
$d = "interim/2026-12-16-convergence"
$r = "runs/extension-data"
$b = "runs/water/weekly"
$base = "$b/duffy-balanced6"
$env:OPENBLAS_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
python "$prev/audit_contact.py" $base $r $r --first 862 --slip "$t/slip.json"
$out = "runs/recheck-extension"
New-Item -ItemType Directory -Path $out
foreach ($k in 862..864) {
    python "$c/sliding_transport.py" $base --history-only $k --check
    foreach ($s in "plus","minus") {
        python "$c/transport_response.py" $base $s "$out/fb$k$s.json" --step $k
        python "$a/endpoint.py" $base $r "$out/ep$k$s.json" $s --step $k --depth 15 --moments $r
    }
    python "$c/feedback_857.py" $out --step $k --check
    python "$a/join_endpoint.py" $out $r --step $k --check
}
~~~

`--moments` は記録のハッシュと各時点の補正済み係数、面の節点対応、深さを照合し、積分後の検算を再実行する。積分から再計算するときは新しい出力先で `--moments $r` を省き、必要に応じて `--workers 7` を指定する。滑り場を再計算する場合は両方向で `python "$d/slip_space.py" $b $s "$out/cert$s.json" --last 864` を実行する。

## Griffiths 斜面

**元の接続で自重 99.9231127% まで収束した。全自重では未収束。** [前回の 99.9161781%](../2026-12-16-continued/README.ja.md)から 0.0069346 ポイント前進した。残りは全自重の 0.0768873%。Tri6 の 6,400 要素、13,041 節点、3 点積分、F = 1.35 を維持した。節点の移動、対角線の変更、材料の平滑化は採用していない。

- [荷重列の組み直し](recipe.json)では前回の解を予測に使った。途中の増分を動かし、追い越した荷重を除いてその先を解き直す。補助試行は直前の採用状態の応力から毎回やり直し、最後の釣り合い解だけを履歴に入れる。最終経路は最初の 66 増分を共有する。反復回数や荷重刻みは検算対象の力学条件を変更しない。
- [確定解](slope.json)は単調増加する 68 増分。Python と別実装の Rust で再検算した。全増分の自由度の最大相対残差は 7.464 × 10⁻¹⁰、反力差は 1.957 × 10⁻¹⁰ kN、応力差は 1.493 × 10⁻¹¹ kPa 以下。最後の最大変位は 14.41125 mm。全自重での 661 地点の参照変位とは比較していない。
- [終端の接線剛性](tangent.json)では最後の増分の開始応力を固定した。荷重率 +10⁻⁸ の予測では、接線行列の差の Frobenius ノルムが 1,000 kPa を超えた積分点は 18,716 のみ。要素 6,238 の 3 番目で、座標は (9.09896, 9.91667) m。要素と積分点の番号は 0 始まり。全体接線行列の行列式の符号も変わった。
- [局所ひずみを指定した補助試行](fold.json)では、この積分点でひずみの一成分を 10⁻⁶ 進めると荷重率が 0.9992311271 から 0.9991758145 に下がった。この枝の折り返しを示す結果で、斜面の物理的な限界荷重は決定できない。補助試行は採用経路に含めない。[次の荷重の試行](switch.json)では全自重、現在値 +1/65536、現在値 +1/16777216 のいずれも採用条件を満たさなかった。

### 同じ履歴の再現

[前回の再計算手順](../2026-12-16-continued/README.ja.md)で Rust 検証器を用意する。データ ZIP にある `previous.npz` は前回の 70 増分、`original.npz` は今回の 68 増分。中間の試行解を最終解として扱わない。下記は前節の変数を使う。

~~~powershell
$lib = if ($env:CARGO_TARGET_DIR) { "$env:CARGO_TARGET_DIR/release" } else { "target/release" }
$exe = "$lib/plane-check.exe"
python "$prev/verify_tri6.py" "$r/original.npz" $exe "$r/previous.npz" runs/verified-original 60
python "$t/resume_tri6.py" "$r/previous.npz" $exe runs/reproduced-extension
python "$t/diagnose.py" "$r/original.npz" runs/recheck-tangent --fixed
python "$t/trace_fold.py" "$r/original.npz" runs/recheck-fold.npz --change --budget 320
python "$prev/switch.py" "$r/original.npz" runs/recheck-switch.json
python -m unittest discover -s $t
python "$t/publish_extension.py" runs/review-extension $r "$r/previous.npz" "$r/original.npz" $r
~~~

線形代数ライブラリーや丸めにより終盤の分岐が変わり得る。別環境で再計算したときも、履歴、接続、残差、応力を改めて照合する。
