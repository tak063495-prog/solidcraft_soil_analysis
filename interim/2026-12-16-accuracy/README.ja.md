# C-02 の連続面検算と Griffiths 斜面の変位差

ローカルでは `runs/SolidCraft-Accuracy-1216.zip` を展開して `index.html` を開く。斜面の載荷履歴、661 地点での変位差、C-02 の判定値をオフラインで確認できる。再計算用データは別添の `runs/SolidCraft-Accuracy-1216-Data.zip` に収録した。数値検証用のベータ版であり、設計・施工の判断には使えない。

Git から閲覧用 ZIP を作るにはリポジトリ直下で次を実行する。Python 3.11 以降の標準ライブラリーを使う。

~~~powershell
python interim/2026-12-16-accuracy/publish.py runs/Review-Accuracy
~~~

## C-02

[前回の数値検算](../2026-12-16-completion/README.ja.md)では 858〜4156 の正負計 6,598 件が基準内だった。今回はその先頭から、各時点の変位を d6 からの整数補正量（10⁻¹⁸ m 単位）に変換して固定した。接触履歴は増分 857 までの検算済みの状態から引き継いだ。積分の細分中に候補変位を更新せず、初めて滑る区画を含めた応答の上限と、過去の滑りの誤差を考慮した。対象は連続面でつり合う補正解の近傍で、既存の d6 保存値自体や全荷重経路の唯一性を保証するものではない。

| 増分 | 方向 | 履歴誤差の上限 | 相対力残差の上限 | 補正解との変位誤差上限 |
|---|---|---:|---:|---:|
| [858](../2026-12-12-contact-trace/contact-travel/fixed-858.json) | 正 | 5.0612146 × 10⁻¹¹ | 9.3574424 × 10⁻¹¹ | 0.668277 pm |
| 858 | 負 | 5.0615670 × 10⁻¹¹ | 9.3579559 × 10⁻¹¹ | 0.668290 pm |
| [859](../2026-12-12-contact-trace/contact-travel/fixed-859.json) | 正 | 5.4831542 × 10⁻¹¹ | 9.3129482 × 10⁻¹¹ | 0.718871 pm |
| 859 | 負 | 5.4835214 × 10⁻¹¹ | 9.3134444 × 10⁻¹¹ | 0.718893 pm |

上限は履歴を含み、基準は 1 × 10⁻¹⁰ 未満のままとした。1 pm は 10⁻¹² m。増分 858 は初回の細分で上限が両方向とも約 1.3064 × 10⁻¹⁰ だった。619 区画中 268 区画を 1 段深く再積分し、粗い計算との整合を確認した。増分 859 は [履歴の伝達](../2026-12-12-contact-trace/contact-travel/transport-859.json)と [応答の評価](../2026-12-12-contact-trace/contact-travel/feedback-859.json)により、履歴誤差の上限を正方向で 1.06330072 × 10⁻¹⁰ から 5.4831542 × 10⁻¹¹ へ、負方向で 1.06337362 × 10⁻¹⁰ から 5.4835214 × 10⁻¹¹ へ縮めた。さらに 648 区画のうち 370 区画を再積分した。増分 860〜4156 は数値検算までで、接線力の厳密な区間保証は未完了である。

増分 860 の [履歴応答](../2026-12-12-contact-trace/contact-travel/feedback-860.json)まで計算した。履歴誤差の上限は正方向 6.0314892 × 10⁻¹¹、負方向 6.0318781 × 10⁻¹¹。増分 860 自体の連続面積分と力の判定は含まない。次回は `endpoint.py` に `--step 860` を指定し、新規の出力先に正負それぞれ `ep860plus.json`、`ep860minus.json` を作成できる。

[滑りの検算](slip.json)では、補正した変位の誤差も含めて、保存経路の滑り場と符号付きの滑りの相対差を評価した。d4、d5、d6 では増分 830〜859 の全点で両指標が 0.1% 以下だった。p8 で過去に基準を超えた増分は `exceeds` に明記した。ここでの範囲は各増分の終点であり、時間方向の途中の状態には拡張していない。

## Griffiths 斜面

[変位比較と再計算手順](SLOPE.ja.md)に、全自重まで到達した 15 経路と、途中停止した 21 経路の検算を掲載した。F = 1.35 固定で、内部節点を 1/4 ずらした 6,400 要素の相対 L² 差は最小 7.1161%。元の要素接続では 99.0845% まで。別形式の 800 要素では 3.6638% まで縮まったが、載荷刻みへの依存が残る。

## C-02 の再計算

[継続履歴](../2026-12-12-contact-trace/CONTINUATION.ja.md)にある d6 等のデータと、[前回の再計算](../2026-12-16-completion/README.ja.md)で生成した `surface-plus.npz` と `surface-minus.npz` を使う。Python、NumPy、SciPy、Rust が必要。以下はリポジトリ直下で実行する。出力先は新規のディレクトリを指定する。検算記録は Git で固定済みの値と照合し、上書きしない。

~~~powershell
$a = 'interim/2026-12-16-accuracy'
$c = 'interim/2026-12-12-contact-trace'
$d = 'interim/2026-12-16-convergence'
$b = 'runs/water/weekly'
$base = "$b/duffy-balanced6"
$fields = "$b/completion-1216/precise"
$out = 'runs/verify-endpoints'
New-Item -ItemType Directory -Path $out
$env:OPENBLAS_NUM_THREADS = '1'
foreach ($side in 'plus','minus') {
    python "$a/endpoint.py" $base $fields "$out/ep$side.json" $side --workers 7
    if ($LASTEXITCODE) { throw '858' }
}
python "$a/join_endpoint.py" $out $fields --check
python "$c/sliding_transport.py" $base --history-only 859 --check
foreach ($side in 'plus','minus') {
    python "$c/transport_response.py" $base $side "$out/fb859$side.json" --step 859
}
python "$c/feedback_857.py" $out --step 859 --check
foreach ($side in 'plus','minus') {
    python "$a/endpoint.py" $base $fields "$out/ep859$side.json" $side --workers 7 --step 859
    if ($LASTEXITCODE) { throw '859' }
}
python "$a/join_endpoint.py" $out $fields --step 859 --check
python "$c/sliding_transport.py" $base --history-only 860 --check
foreach ($side in 'plus','minus') {
    python "$c/transport_response.py" $base $side "$out/fb860$side.json" --step 860
}
python "$c/feedback_857.py" $out --step 860 --check
foreach ($side in 'plus','minus') {
    python "$d/slip_space.py" $b $side "$out/cert$side.json" --last 859
}
python -m unittest discover -s $a
~~~

[再計算処理](endpoint.py)は正負を別々に実行できる。計算量の大きい接触積分を省いて結果を確認する場合は、データ ZIP を展開し、`$out` と `$fields` を同じ展開先に変更して [照合処理](join_endpoint.py)を `--check` 付きで実行する。これには同じ変位ファイルが必要となる。
