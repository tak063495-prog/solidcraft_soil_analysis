# 接触面の結果をオフラインで確認する

[湿潤接触面の例](joint-review-cycle.html)をローカルに保存し、ブラウザーで開いてください。単一の HTML ファイルに32個の積分点と7工程の表示データを収めています。閲覧にサーバーやネット接続は不要です。

点の間で起きた滑りは、積分点の表示だけでは確認できません。積分点の配置を変えて感度を調べるには[求積の設定と複数の解析結果の比較](JOINT_QUADRATURE.ja.md)を参照してください。

## 例で確認できること

1. 「工程」で shear、open、recontact を順に選ぶと、接触面の滑り・開離・再接触が分かります。「接触状態」は積分点ごとに固着・滑り・開離を表示します。
2. 「有効接触圧」を選び、「選択工程に合わせる」にすると、その工程内の小さな差を色で比較できます。工程間を比較する際は「全工程で共通」に戻します。既定は全工程共通です。
3. 点をクリックするか、番号または積分点一覧から選択すると、右側にその点の物理量と工程履歴が表示されます。積分点の番号は0始まりです。履歴図の点をクリックして工程を切り替えることもできます。
4. ドラッグで回転、Shift を押しながらドラッグで移動、ホイールまたは＋と−で拡大縮小できます。重なった点は、上面・正面など別の方向から見るか、一覧から選択してください。

図は変形前の位置で、色付きの丸は積分点です。丸の面積は積分重みを表しません。接触面の集計には選択した面の有効な点だけを使い、平均は元の面積重みを使います。相対力残差は解析全体の値です。掘削などで無効になった点は灰色で示し、現在値の欄は「—」とします。全点が無効な場合も平均や極値を0と誤表示しません。

接触圧・せん断応力は kPa、開口量・法線ギャップ・累積塑性滑りは mm です。湿潤ケースでは有効接触圧・物理水圧・全法線圧を別々に表示します。圧縮を正とし、全法線圧は有効接触圧と物理水圧の和です。摩擦限界の算出には有効接触圧を用います。[湿潤接触面の計算方法](JOINT_WATER.ja.md)

## 開離・再接触で増えた塑性散逸を調べる

[湿潤柱の 7 工程](joint-review-cycle.html)で表示項目を「累積塑性散逸」に切り替える。点の分布と選択点の履歴は単位面積当たりの値（J/m²）、上の「面積積分」と「工程ごとの仕事と散逸」は有効な積分点の面積を掛けて足した値（J）である。「工程ごとの仕事と散逸」の工程名を選ぶと、その時点の分布に戻れる。

|工程|累積塑性散逸 (J)|前の工程からの増分 (J)|弾性エネルギー (J)|
|---|---:|---:|---:|
|shear|5.422348|5.422348|1.317476|
|open|5.422348|0|0|
|recontact|7.020125|1.597777|5.755054|

この例の open では全 32 点が開離する。圧力と弾性エネルギーがゼロになっても、せん断時に生じた塑性散逸は履歴に残る。再接触の工程だけで増えた量は 1.597777 J である。

- 「接触面」で 1 面を選ぶと、集計表と CSV の対象も変わる。「全工程の集計を CSV で保存」は表示を丸める前の数値を出力する。先頭列は画面と同じ 1 始まりの工程番号。
- 「累積数値散逸」は離散化に伴う量で、塑性散逸と区別する。各点の累積終点仕事は、現在の弾性エネルギーから設置時の弾性エネルギーを引き、両散逸を足した量と照合している。接触面の終点仕事は除荷で負になる場合がある。地盤全体の外力仕事とは範囲が異なる。
- 初回、前工程と有効点や世代が異なる場合、または有効点が 0 の場合は、増分を「—」と表示する。CSV では空欄になる。開離していても接触則が有効な点は集計に含める。撤去や結合拘束で無効になった点は除く。
- 全工程に仕事とエネルギーの項目がない旧形式の抜粋では、この表示は省略される。一部の項目だけが欠けているときや、積分結果が解析の集計に合わないときは、出力前にエラーで停止する。

## 接触面を一部だけ再設置したとき

[部分再設置の例](joint-review-rebirth.html)では、同じ接触面 Seam の2枚の三角形で世代が異なります。最後の工程 partial_rebirth の有効面積は 0.5 m² です。点 #16 は第2世代で接触が有効です。点 #0 は片側の所有要素を撤去したため無効で、第1世代の履歴が保存されています。一覧でも世代を確認できます。

- 紫色の「結合拘束」は両側の節点変位を拘束する新設前や撤去後の状態です。接触ばねの「固着」とは区別し、接触圧・滑り・水圧の集計から除きます。
- 新設方式と新設時点の接触圧・せん断応力を、工程終了時の釣合い後の数値と分けて表示します。新設時に無応力でも、工程終了時の接触圧は正になることがあります。
- 累積塑性滑りは現在の世代内の値です。履歴の線は無効・結合拘束の区間と世代の境界で切れます。解除した時点の全保存履歴を調べる場合は下記の世代 JSON を使います。

## 手元の結果を表示する

リポジトリ直下で Python と NumPy を使います。既存ファイルは上書きしません。出力フォルダーをあらかじめ用意してください。

```powershell
python tools/export_joint_review.py runs/job/analysis/stage-results.json runs/job/review.html
```

この方法では積分点の位置だけを表示します。接触面の輪郭も表示する場合は、解析に使ったメッシュと信頼できるソルバーを指定します。次の例は同梱サンプルと同じ入力を使った通常の施工解析です。

```powershell
cargo build --locked --release --bin soil-fem-3d
$solver = "target/release/soil-fem-3d.exe"
$mesh = "examples/joint-water-column-tet10-mesh.json"
New-Item -ItemType Directory -Path runs/review-example -ErrorAction Stop
& $solver solve-stages $mesh examples/ground-joint-water-mc.json examples/stages-joint-water-cycle.json runs/review-example/cycle.json
if ($LASTEXITCODE) { throw "solve-stages" }
python tools/export_joint_review.py runs/review-example/cycle.json runs/review-example/cycle.html --mesh $mesh --solver $solver
```

Windows 以外では実行ファイル名の `.exe` を外します。ソルバーの `mesh-identity` で解析結果に記録されたメッシュの SHA-256 と照合し、両側の面上の点位置を形状関数から検算します。輪郭はA側の面を使用し、Tri6 の辺は2次曲線を4区間の折れ線で近似します。各点の値を空間補間した等値面は生成しません。

SolidCraft の CAD 連携環境がある場合は、`scripts/Invoke-Joints.ps1` の既存の呼び出しに `-JointReview` を付けると、力学監査の終了後にジョブ直下へ `joint-review.html` を追加します。既定の実行には影響しません。

新設を含む /15 は `solve-stages` の結果を直接指定します。次の例ではブラウザー用の単一ファイルと、ParaView 用の時系列ファイルを両方作成します。

```powershell
$d = "interim/2026-12-12-joint-review/partial-face-rebirth"
$out = "runs/partial-rebirth"
New-Item -ItemType Directory -Path $out -ErrorAction Stop
& $solver solve-stages "$d/mesh.json" "$d/ground.json" "$d/case.json" "$out/run.json"
if ($LASTEXITCODE) { throw "solve-stages" }
python tools/export_joint_review.py "$out/run.json" "$out/review.html" --mesh "$d/mesh.json" --solver $solver
python tools/export_joint_birth.py "$d/mesh.json" "$out/run.json" "$out/vtu"
```

`vtu/joints.pvd` で `joint_generation`、`joint_prebirth_tied`、`active` を確認できます。VTU は無効な点にも保存値を含むため、現在の接触を評価するときは `active = 1` に限定します。`joint-generations-NNN.json` は工程ごとの台帳です。VTU 出力には meshio が必要です。

## 対象と検証範囲

- 完走した `soil-fem-stage-result/9`（乾燥）、`/13`（湿潤）、`/15`（接触面の新設）の Tri3・Tri6 接触面が対象です。保存された各工程の結果を読みます。途中の棄却試行と材料小区間は表示しません。
- 表示前に、工程順・点数・点番号・両側節点変位からの相対変位・応力の分解・水圧と有効圧の和・摩擦限界などを照合します。表示用の整合性検査であり、独立した力学監査や精度の認証は別途必要です。サンプルは P4/N512 の次数比較とは異なる Tet10 施工問題です。
- 乾燥の column・excavation と湿潤の cycle・flow・prescribed・soil で実求解し、6ケースとも `export_stages.py` と `verify_stage_package.py` の検査が完了しました。各 HTML を通信無効の Edge で開き、工程選択・積分点選択・一覧・表示項目を検査しました。CAD から新規モデルを作る一連の処理は今回未検証です。
- 出力には積分点の座標・要素番号・結果値・ファイル名・ハッシュが含まれます。共有時にはモデル情報の扱いを確認してください。
- 単体検査は `python tools/test_export_joint_review.py -v` で実行できます。[接触面の新設・部分再設置の検証結果](../interim/2026-12-12-joint-review/README.ja.md)も参照してください。
