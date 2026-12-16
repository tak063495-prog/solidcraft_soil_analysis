# 地盤解析ベータ版の検証結果

ローカル配布版は `runs/SolidCraft-Refinement-1216.zip` です。展開後に `index.html` を開くと、計算済みの結果をオフラインで確認できます。画面上部で NC-01、C-02、Griffiths を切り替えます。計算を再現する場合は Windows x64 で `Run.cmd` を使います。対象は NC-01 の11条件です。

| 試験 | 確かめた範囲 | 残る不確かさ |
|---|---|---|
| [NC-01](data/cells.json) | 一定外圧の乾燥供試体で11条件、全44工程が完了 | 実地盤や元の拘束条件への適用、連続体の厳密解との差 |
| [C-02](CONTACT.ja.md) | 正負両方向で細分を変えた2経路ずつ、各4,156増分。法線力の積分誤差を含めた判定は全16,624件が基準内 | 接線力の連続面での補正を含む別検証は[857まで](../2026-12-12-contact-trace/CONTINUATION.ja.md)。858は過去の履歴からの寄与のみ |
| [Griffiths](SLOPE.ja.md) | 静的なつり合いの限界を 1.375 以上 1.398 未満に限定。平面ひずみ12経路の586増分を二つの実装で検算 | 6,400要素、F = 1.35 固定は自重99.0845%まで。段階低減では全自重で F = 1.338194 まで。変位の空間収束や破壊時の係数は未確定 |

このベータ版は数値検証用です。設計・施工の判断には使えません。各試験の単位、荷重履歴、接触条件は別々に設定しています。

## NC-01 の再計算

1. まず `Run.cmd` で **1** を選び、192要素の短い計算で実行環境を確認します。
2. 局所沈下を比較する場合は **B** を選びます。2,592要素で底面と側面付近を細分したモデルです。画面の初期表示も B です。
3. 計算が完了したら画面下の「再計算と照合」から、表示されたジョブフォルダーの `comparison.json` を読み込みます。工程の診断値と、計算時間以外の出力が一致するかを表示します。古い `diagnosis.json` でも工程の診断値を確認できます。
4. **6** は比較用の6,144要素です。実行時間と保存容量が増えるため、比較だけの場合は保存済みの結果を使えます。各工程の平均沈下と反力などは `results.csv` で、比較表の詳細は `cells.json` で確認できます。

### 条件

一辺1 mの乾燥供試体で、底面を固定し側面を自由としました。初期つり合い、載荷、除荷、上半分の撤去を順に行います。掘削で露出する面に100 kPaの圧力を維持します。全撤去時の底面鉛直反力は、外圧による100 kNと残る下層の自重10 kNの合計110 kNです。上層を除いた後に外圧も取り去る試験とは荷重が異なります。

[モデル9のメッシュ](../../examples/nc-cell-t1536-corner-mesh.json)と[モデルBのメッシュ](../../examples/nc-cell-t2592-balanced-mesh.json)は、共通の[地盤データ](../../examples/ground-nc-cell.json)と[工程データ](../../examples/stages-nc-cell-refined.json)を使えます。要素の配置を変え、材料定数と収束基準は維持しました。今回の新規8計算を含め、全工程の相対力残差の最大値は6.178×10⁻¹¹未満です。

### 上層撤去後の変位差

表はすべて6,144要素の解との比較です。体積での相対 L² 差、残存領域での変位ベクトル差の最大値、下層上面での鉛直変位差の最大値を分けています。最大値は上限を µm で示します。

| 選択 | 要素数 | 体積の相対 L² 差 | 変位の最大差 | 上面の最大差 |
|---|---:|---:|---:|---:|
| 4　従来 | 1,536 | 0.5453% | 55.060 | 6.401 |
| 9　底面と側面 | 1,536 | 0.2573% | 15.764 | 1.935 |
| A　側面の幅125 mm | 1,536 | 0.3157% | 10.972 | 2.580 |
| 5　従来 | 2,592 | 0.2230% | 22.511 | 1.542 |
| B　底面と側面 | 2,592 | **0.0941%** | **8.353** | **0.662** |

同じ要素数で4から9、5からBへ変えると、4工程すべてで3指標とも小さくなりました。1,536要素では9が体積の差で、Aが変位の最大差で有利です。B の上層撤去後の平均沈下は0.815574 mm、比較用は0.815566 mmです。比較用メッシュ自体にも離散化の影響があり、この差を絶対誤差とはみなしません。

[メッシュ生成](graded.py)では、Bの水平境界を (0, 4, 10, 16, 22, 28, 32) / 32 m、下層の高さを (0, 1, 3, 6, 9, 12, 16) / 32 m としました。全要素の中間節点を両端の中点に揃えています。[変位差の計算](compare_cell.py)は二つのメッシュの境界を重ねて領域を分け、共通領域で二次の変位場を扱います。下層上面では三角形の内部と辺で鉛直差の極値を調べます。画面の97×97点の表示は比較表の最大差の算出には使いません。

## 結果ファイルの照合方法

計算時間は同じ入力で再実行しても変わります。ファイル全体の SHA-256 は改変の検出に残し、同時に [Python](fingerprint.py) と [Rust](fingerprint.rs) で計算時間の数値だけを0に置き換えた SHA-256 を求めます。どちらも改行や空白を含めたほかの全バイトを保持し、出力ファイルは書き換えません。元の診断値のハッシュと同じファイルを読んだことも確認します。

[11条件の照合値](data/numerical.json)には元ファイルのハッシュ、時刻に依存しないハッシュ、置き換えた項目数を収録しました。別環境で演算結果の末尾が変わった場合も不一致になります。診断値が一致しても、結果全体の一致を示すには後者の照合が必要です。この機能は手元で再計算した結果を比較するためのもので、外部から渡されたハッシュの真正性を保証しません。

## 再現手順

リポジトリ直下で実行します。前回の[検算環境](../2026-12-16-convergence/README.ja.md)に加え、ブラウザー試験には Playwright と Edge を使います。下のコマンドで生成するファイルは作業用の空のフォルダーに出します。Python の最適化オプションは使わないでください。

~~~powershell
$x="interim/2026-12-16-refinement"
$b="runs/water/weekly"
$z="$b/convergence-1216"
$w="$b/priorities-1216"
$exe="$b/nc-pressure/soil-fem-3d.exe"
$out="runs/refinement-recheck"
New-Item -ItemType Directory -Path $out
$env:OPENBLAS_NUM_THREADS=1
$env:OMP_NUM_THREADS=1
$env:RAYON_NUM_THREADS=1
python -m unittest discover -s $x -p test_archives.py
~~~

元ジョブが必要な処理では、前回の192・1,536要素と前々回の2,592要素の結果を保持します。配布版には各入力を収録しました。結果ファイルを含む巨大なジョブや再開用チェックポイントは収録していません。再計算のたびに時間の記録が変わるため、配布時の検算記録を完全に再構成するには元の結果が必要です。

~~~powershell
$cases="edge","mild","tight","base","corner","align","balanced","reference"
python "$x/graded.py" $exe $out @cases
python "$x/cell_check.py" $exe $out @cases
foreach ($k in ($cases + @("old","2592"))) {
    if ($k -eq "reference") { continue }
    $job="$out/$k"
    if ($k -eq "old") { $job="$z/z3-7-12_2" }
    if ($k -eq "2592") { $job="$w/inward-2-3" }
    python "$x/compare_cell.py" $job "$out/reference" "$out/$k-ref.json"
}
python "$x/fingerprint.py" $out $z $w "$out/numerical.json"
~~~

### 配布版の生成と動作確認

[接触試験](CONTACT.ja.md)と[斜面試験](SLOPE.ja.md)の結果が揃った記録先を指定します。Cargo のビルド先を変更している場合は、その下の release/deps に読み替えてください。以下は依存ライブラリーが1版ずつ入っている場合の例です。

~~~powershell
$out="$b/refinement-1216"
$dest="runs/recheck/SolidCraft-Refinement-1216"
$edge="C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe"
cargo build --locked --release --lib
$lib="target/release/deps"
$sha=(Get-Item "$lib/libsha2-*.rlib").FullName
$json=(Get-Item "$lib/libserde_json-*.rlib").FullName
rustc --edition 2024 "$x/fingerprint.rs" -L "dependency=$lib" --extern "sha2=$sha" --extern "serde_json=$json" -O -o "$out/fingerprint.exe"
python "$x/kit.py" $out $z $w $exe $dest
python "$x/evidence.py" $out "$dest-Data.zip"
python "$x/smoke.py" "$dest.zip" $edge "$out/screens-192"
python "$x/smoke.py" "$dest.zip" $edge "$out/screens-2592" --balanced
~~~

別添の `SolidCraft-Refinement-1216-Data.zip` は、斜面の12経路、C-02の d7・d8 の全節点履歴と再検算値、比較表を収録します。各 ZIP は外側の `.zip.sha256` と、展開後の `SHA256SUMS.txt` の両方で確認できます。

別添 ZIP の展開先を `$data` とし、[斜面試験の手順](SLOPE.ja.md)でビルドした replay.exe を指定すると、[検算スクリプト](check_data.py)で26ファイルのハッシュ検査、C-02のd7とd8間の節点変位差・接触力差の再計算、12経路の斜面解析の再生を行えます。C-02の元のd6履歴は別添に含まれません。接触則の再実行には[元の保存経路](CONTACT.ja.md)も必要です。

~~~powershell
python "$x/check_data.py" $data "$out/replay.exe"
~~~
