# 接触面の求積を変えて結果を比較する

[静水圧に戻したときの滑り分布](../interim/2026-12-13-tri6-contact/reset.svg)では、既定の32点すべてが固着しても、点と点の間には滑りが残りました。接触状態が面の途中で変わる問題では、節点変位のほかに、滑り・開離の面積や滑りの面積分を確認してください。

- [浸透流を与えた繰返しせん断の比較](../interim/2026-12-13-tri6-contact/combined.html)で、比較したい行を選んで「滑り面積」に切り替えると、最後の静水圧への切替えで差が出ます。「A側の水圧合力 Z」はどの条件でも一致します。[変位場から評価した上下限](../interim/2026-12-13-tri6-contact/RESET.ja.md)も確認できます。
- [湿潤柱の11条件](../interim/2026-12-13-tri6-contact/wet.html)では、変位が近い場合も塑性滑りの面積分に差が生じます。比較基準は対称 Q24 です。求積の次数を上げたとき、差が単調に小さくなるとは限りません。

## 設定

施工入力の `joint_system` 内に次の項目を加えます。[浸透・せん断試験の入力例](../examples/stages-joint-water-reset.json)は対称 Q12 です。既存の材料、面名、剛性、増分幅などの設定を残してください。

```json
"contact_quadrature": { "kind": "symmetric", "order": 12 }
```

| 指定 | Tri6 1面の点数 | 配置 |
|---|---:|---|
| 省略 | 16 | 従来の Duffy Q4 |
| `duffy` | Q² | A側の局所頂点順に配置 |
| `symmetric` | 3Q² | 3通りの循環順に配置し、各組の重みを1/3にする |

Q は `order` で指定する4以上24以下の整数です。指定は同じ解析のすべての接触面に適用されます。一次の三角形面では省略してください。対称版では点群の全体を使って1回の平衡を解き、各点の接触履歴を個別に更新します。点数が増えるほど計算・保存の負担も増えます。地盤要素の積分や[水圧外力の求積](JOINT_WATER.ja.md)はこの設定で変更されません。

再開時は元の入力と求積条件を保持してください。別の次数や配置を比較するときは、初期状態から別々に計算します。点の位置が異なるため、異なる実行の同じ点番号を直接比較することはできません。

## 手元で試す

リポジトリ直下、PowerShell 7、プロジェクトの Python 環境で実行します。既存の分割済みメッシュを使うため CAD は不要です。新しい保存先を指定してください。

```powershell
$ErrorActionPreference = 'Stop'
cargo build --release --locked --bin soil-fem-3d
if ($LASTEXITCODE) { throw "build failed" }
$solver = 'target/release/soil-fem-3d.exe'
$mesh = 'examples/joint-water-column-tet10-mesh.json'
$ground = 'examples/ground-joint-water-mc.json'
$source = 'examples/stages-joint-water-reset.json'
$out = 'runs/compare-joint-reset'
New-Item -ItemType Directory -Path $out | Out-Null
$case = Get-Content -LiteralPath $source -Raw | ConvertFrom-Json
$case.joint_system.PSObject.Properties.Remove('contact_quadrature')
$case | ConvertTo-Json -Depth 80 | Set-Content -Encoding utf8NoBOM "$out/default.json"

& $solver solve-stages $mesh $ground $source "$out/q12-result.json"
if ($LASTEXITCODE) { throw "Q12 failed" }
& $solver solve-stages $mesh $ground "$out/default.json" "$out/default-result.json"
if ($LASTEXITCODE) { throw "default failed" }
python tools/compare_joint_runs.py --mesh $mesh --solver $solver --output "$out/comparison.html" "$out/q12-result.json" "$out/default-result.json"
if ($LASTEXITCODE) { throw "comparison failed" }
```

生成した `comparison.html` をブラウザーで開いてください。出力名の拡張子を `.json` に変えると同じ計算結果を数値で保存できます。出力先に既存ファイルを指定すると停止します。1件を詳しく見るには[接触面の分布と履歴の出力](JOINT_REVIEW.ja.md)を使ってください。

## 比較表の読み方

先頭の解析結果が比較基準です。同じソルバー・メッシュ・地盤を使い、接触求積以外の施工入力をそろえてください。結果に記録された識別子・入力を突き合わせ、メッシュから積分点を再構成します。`--solver` はメッシュ照合に使う、信頼できる実行ファイルを指定してください。比較には完了済みの結果が2件以上必要です。

- 初期釣合いと各工程の終端で比較します。節点変位の相対差は全節点の3成分、滑り面積分の相対差は有効点の塑性滑りベクトルを面積積分した3成分を、全時点について並べた相対 L2 差です。符号が打ち消し合うことがあり、累積量とは区別が必要です。基準のノルムがゼロの場合は相対差を表示しません。
- 水圧荷重は面ごとの節点力から再組立てして照合します。表示する平均物理水圧には有効な接触点を使います。開離した点でも水圧が残ることがあります。圧縮を正として平均全圧は平均有効接触圧に平均物理水圧を足します。
- 試行した増分や採否が違う場合、結果には履歴の差も含まれます。滑り面積は現在の滑り点の重みの和で、積分点の間にある滑りは拾えません。比較は感度を調べるためのもので、力学的な受入検証や連続解に対する精度の保証は別途必要です。

`cargo build --locked --release --example joint_accepted_history` で受理履歴の出力例もビルドできます。実行方法と適用条件は[固定した受理履歴での検証](../interim/2026-12-13-tri6-contact/RESET.ja.md)を参照してください。
