# 接触面の結果をオフラインで確認する

[湿潤接触面の例](joint-review-cycle.html)をローカルに保存し、ブラウザーで開いてください。単一の HTML ファイルに32個の積分点と7工程の表示データを収めています。閲覧にサーバーやネット接続は不要です。

## 例で確認できること

1. 「工程」で shear、open、recontact を順に選ぶと、接触面の滑り・開離・再接触が分かります。「接触状態」は積分点ごとに固着・滑り・開離を表示します。
2. 「有効接触圧」を選び、「選択工程に合わせる」にすると、その工程内の小さな差を色で比較できます。工程間を比較する際は「全工程で共通」に戻します。既定は全工程共通です。
3. 点をクリックするか、番号または積分点一覧から選択すると、右側にその点の物理量と工程履歴が表示されます。積分点の番号は0始まりです。履歴図の点をクリックして工程を切り替えることもできます。
4. ドラッグで回転、Shift を押しながらドラッグで移動、ホイールまたは＋と−で拡大縮小できます。重なった点は、上面・正面など別の方向から見るか、一覧から選択してください。

図は変形前の位置で、色付きの丸は積分点です。丸の面積は積分重みを表しません。接触面の集計には選択した面の有効な点だけを使い、平均は元の面積重みを使います。相対力残差は解析全体の値です。掘削などで無効になった点は灰色で示し、現在値の欄は「—」とします。全点が無効な場合も平均や極値を0と誤表示しません。

接触圧・せん断応力は kPa、開口量・法線ギャップ・累積塑性滑りは mm です。湿潤ケースでは有効接触圧・物理水圧・全法線圧を別々に表示します。圧縮を正とし、全法線圧は有効接触圧と物理水圧の和です。摩擦限界の算出には有効接触圧を用います。[湿潤接触面の計算方法](JOINT_WATER.ja.md)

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

## 対象と検証範囲

- 完走した `soil-fem-stage-result/9`（乾燥）と `soil-fem-stage-result/13`（湿潤）の Tri3・Tri6 接触面が対象です。保存された各工程の結果を読みます。途中の棄却試行、材料小区間、接触面の新設を含む /15 は表示しません。
- 表示前に、工程順・点数・点番号・両側節点変位からの相対変位・応力の分解・水圧と有効圧の和・摩擦限界などを照合します。表示用の整合性検査であり、独立した力学監査や精度の認証は別途必要です。サンプルは P4/N512 の次数比較とは異なる Tet10 施工問題です。
- 乾燥の column・excavation と湿潤の cycle・flow・prescribed・soil で実求解し、6ケースとも `export_stages.py` と `verify_stage_package.py` の検査が完了しました。各 HTML を通信無効の Edge で開き、工程選択・積分点選択・一覧・表示項目を検査しました。CAD から新規モデルを作る一連の処理は今回未検証です。
- 出力には積分点の座標・要素番号・結果値・ファイル名・ハッシュが含まれます。共有時にはモデル情報の扱いを確認してください。
- 単体検査は `python tools/test_export_joint_review.py -v` で実行できます。
