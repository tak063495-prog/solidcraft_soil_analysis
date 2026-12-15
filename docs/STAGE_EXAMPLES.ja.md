# 手元のメッシュで施工解析を実行する

Windows で次のコマンドをリポジトリ直下から PowerShell 7 で実行する。あらかじめ解析環境を用意しておく。計算には同梱のメッシュを使うため、CAD の起動も形状の再生成も不要。

```powershell
.\scripts\Invoke-Stages.ps1 -Example WetCycle
```

最後に表示される `index.html` をブラウザーで開く。サーバーもネット接続も不要。解析ごとに `runs\stages-日付-時刻-識別子` が作られる。`-OutputDirectory 'runs\my case'` のように新しいフォルダーを指定することもできる。既存のフォルダーには書き込まない。

## はじめて使う場合

リポジトリ全体の準備には [Setup.ps1](../scripts/Setup.ps1) を使用できる。CAD を導入せずにこのページの例だけを試す場合は、Windows x64、Visual Studio Build Tools の C++ デスクトップ開発環境、rustup、Python 3.13 を用意し、次を実行する。初回は依存パッケージを取得する。

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.lock.txt
cargo build --locked --release
```

Rust のバージョンは [rust-toolchain.toml](../rust-toolchain.toml) で固定している。通常は実行時にもビルドを確認する。既存環境を使うときは `-PythonPath` に Python 実行ファイル、`-SolverPath` に信頼できるビルド済みの `soil-fem-3d.exe` を渡すとよい。検査は Python のアサーションを使うため最適化モードでは停止する。

## 例の選び方

| `-Example` の値 | 工程数（初期状態を含む） | 確認できること |
|---|---:|---|
| [Column](../examples/stages-geostatic-column.json) | 3 | 初期釣合い後に載荷して除荷する。全変位と初期釣合いからの変位の違いが分かる |
| [MccColumn](../examples/ground-geostatic-mcc-column.json) | 3 | 修正 Cam Clay の柱に載荷・除荷する。`-StageMcc` を追加すると[降伏面と塑性体積ひずみ](STAGE_MCC.ja.md)を確認できる |
| [WetCycle](../examples/stages-joint-water-cycle.json) | 7 | 湿潤接触面のせん断、開離、再接触、逆方向の載荷を追う。積分点は 32 点 |
| [WetRefined](../examples/stages-joint-water-refined.json) | 7 | 工程ごとに接触分割数と最小増分を指定し、滑りと散逸の誤差による棄却を調べる |
| [SeepageReset](../examples/stages-joint-water-reset.json) | 9 | 浸透流から載荷を始め、最後に静水圧へ戻す。接触面は 864 点で積分する |

まず WetCycle の表で `open` と `recontact` を比較する。今回の計算では開離面積率が 100 % から 0 % に下がり、平均有効圧は 0 から約 89.02 kPa に戻る。断面図で接触面の上下を、接触面の図で積分点ごとの圧力と滑りを見比べられる。

SeepageReset の最終工程の滑り面積率は約 2.00 %。この値はこの求積則の積分点から求めた値で、厳密解ではない。[同じ変位履歴を別の積分点で再評価した結果](../interim/2026-12-13-tri6-contact/RESET.ja.md)とは、評価対象と点の配置が異なる。[求積設定を変える手順](JOINT_QUADRATURE.ja.md)も参照。

## 接触の刻みを工程ごとに変える

[WetRefined の計算済みレポートを開く](stage-wet-refined.html)　工程表、断面、接触面、試行履歴を 1 ファイルで確認できる。

```powershell
.\scripts\Invoke-Stages.ps1 -Example WetRefined -StageReport
```

初期釣合い後にせん断、開離、再接触、反転、再載荷、復帰を順に解く。まず「試行の診断」で工程を `open` にし、「提案増分幅」の破線を確認する。次に `recontact` に移り、「滑り誤差 / 許容値」「散逸誤差 / 許容値」を切り替える。誤差比が 1 を超えた位置で棄却理由と次の提案幅を確認できる。この例は棄却を強制する試験設定を使わない。WetCycle より計算に時間がかかる。

[入力 JSON](../examples/stages-joint-water-refined.json)をコピーして調整する場合、`settings.boundary_refinements` のキーを境界工程の `name` と一致させる。設定のない工程と初期釣合いは全体の設定を使う。

|項目|指定できる範囲|この例での使い方|
|---|---|---|
|`minimum_increment`|0 より大きく `settings.minimum_increment` 以下|開離時のみ全体の下限の 1/4 まで小さな増分を許す|
|`minimum_contact_substeps`|全体の接触分割下限以上、50,000 以下の整数。全体の指定がなければ 1 以上|再接触と再載荷で局所積分の下限を 4 から 8 に上げる|
| `weight_closed_slip` | `true` で有効。既定は `false`。 `path_error.resolve_slip_path` が必要 | 下の追加試験で再接触にだけ指定する |
| `cap_closed_increment` | `true` で有効。既定は `false`。`path_error.resolve_slip_path` が必要 | 開発版で全点接触後の荷重刻みを調べる。施工例では無効 |
| `cap_sliding_increment` | `true` で有効。既定は `false`。`path_error.resolve_slip_path` が必要 | 開発版で全点が滑っている間の荷重刻みを調べる。施工例では無効 |

開発版の `settings.boundary_refinements.recontact` に `"cap_closed_increment": true` を指定すると、受理した計算の始点・中間点・細分した終点の全接触点が閉じているとき、次の増分案にその工程の基準刻みの半分を上限として適用する。滑りの重み付けと併用するときは、小さいほうを使う。既に小さな提案を広げることはない。棄却時の再試行、他の工程、所定の荷重位置と誤差予算は変わらない。次の増分案は途中保存にも反映する。

同じ 3 時点で全点が滑っているときだけ上限を使いたい場合は、対象工程に `"cap_sliding_increment": true` を指定する。いずれかの点に固着または開離があれば上限を適用しない。両方の上限を同一工程で有効にはできない。全点の滑りが長く続く工程では試行数が増えるため、[せん断工程の比較条件](../interim/2026-12-13-c01-substeps/SLIDING_CAP.ja.md)では初期せん断だけに指定した。

基準刻みが 0.25 で全点が閉じている試験では、進行率 25% の次の位置は 37.5% になる。下の重み付きの例で提案済みの 0.0125 は上限の 0.03125 より小さく、そのまま使う。[検証条件](../interim/2026-12-13-c01-substeps/RECONTACT_INTERVALS.ja.md)で荷重刻みと接触の局所分割の影響を調べるための設定であり、既存の試用版の入力には加えない。

工程別の指定には `joint_system.global_step_control.path_error` が必要で、設定する工程には少なくとも 1 項目を有効にする。工程別の接触分割下限と `contact_history_bisection` は併用できない。これらの指定で力の釣合いや滑り、散逸の許容値は変わらない。

同じ `path_error` の `one_sided_reclosure` は再接触点の片側の傾きから次の試行位置を推定する。使用時は `event_proposal`、`localize_friction_events`、`resolve_slip_path` を有効にする。`settings.mc_seed_void_ratio` は Mohr–Coulomb 材料の初期の間隙比と全変位から間隙比を計算する。初期境界係数が 0 で物体の初期状態から釣合いを解き、物体を途中で除去・追加しない境界工程だけの構成に限る。

再接触途中での[保存と再開](../interim/2026-12-13-c01-substeps/BOUNDARY_CLI.ja.md)も試せる。ここでの 16 分割は設定と履歴を確認するための例で、[3 水準での刻み依存性の検査](../interim/2026-12-13-c01-substeps/RECONTACT_FLOOR.ja.md)とは別に扱う。

### 全点接触後の滑りを重視して刻みを決める

[重み付けした結果を開く](stage-wet-weighted.html)　[通常の結果と比較する](stage-wet-refined.html)

重み付けした例では、再接触の進行率 93.75% で次の増分案が 0.015625 から 0.0125 になり、次の試行位置は 95% になった。初期釣合いを含めて 481 回受理、508 回棄却。全 7 時点で力の釣合いを独立に検査した。

再接触の反力が刻み幅によってどれくらい変わるかを調べたい場合は、`WetRefined` の入力をコピーし、`settings.boundary_refinements.recontact` に `"weight_closed_slip": true` を追加する。新しい出力先で計算する。次はリポジトリのルートから実行する例。

```powershell
$case = 'runs/weighted-wet.json'
New-Item -Path runs -ItemType Directory -Force | Out-Null
python -c "import json,sys; c=json.load(open('examples/stages-joint-water-refined.json')); c['settings']['boundary_refinements']['recontact']['weight_closed_slip']=True; json.dump(c,open(sys.argv[1],'x'),indent=2)" $case
if ($LASTEXITCODE) { throw '入力ファイルを作成できませんでした' }
.\scripts\Invoke-Stages.ps1 -MeshFile examples/joint-water-column-tet10-mesh.json -GroundFile examples/ground-joint-water-mc.json -StageFile $case -OutputDirectory runs/weighted-wet -StageReport
```

始点、中点、細かい側の終点ですべての接触点が閉じている場合だけ、受理後の次の増分案を計算するときに滑り誤差比に 4 を掛ける。これが散逸誤差比以下であれば従来の増分案を使う。試行履歴で「再接触」に該当する `recontact` を選び、受理した試行の「次の増分案」を確認する。工程末には次の増分案を表示しない。判定用の誤差比のグラフに重みは掛けない。

[C-01 の 3 水準の比較](../interim/2026-12-13-c01-substeps/WEIGHTED_STEP.ja.md)では再接触の反力の水準差が小さくなった一方で、再接触中の累積塑性散逸の差は増えた。この例は 16 分割で動作を確認するためのもので、同じ改善率を保証しない。

## 測線を指定する

解析済みのフォルダーから、[沈下分布と全工程の変位履歴](STAGE_PROFILE.ja.md)を追加で作成できる。測線上の同じ位置でも、分離した接触面の上側と下側で異なる変位を取り出せる。

## 積分点の応力経路を調べる

`-StageStress` を指定すると、通常のレビューに加えて [平均応力と偏差応力の図](STAGE_STRESS.ja.md) と全工程の表を `stress` 以下に作る。既存の解析結果からも追加できる。

## 自分の条件を使う

メッシュ、地盤、工程の 3 ファイルを揃える。次は既存の乾燥接触面の例。要素次数は入力メッシュのままで、接触面に沿った節点の分離など幾何の編集は行わない。

```powershell
.\scripts\Invoke-Stages.ps1 `
  -MeshFile examples\joint-column-mesh.json `
  -GroundFile examples\ground-joint-mc.json `
  -StageFile examples\stages-joint-column.json `
  -OutputDirectory 'runs\my case' -StageReview
```

- `-MeshFile` と CAD の生成条件、`-GroundRun`、`-PreparedModel` は同時に使えない。`-Example` も 3 ファイルの代用なので、入力の差し替えには上記の形式を使う。
- `-PrepareOnly` を加えると実行ファイルと入力をコピーし、ハッシュを記録して終了する。この段階では釣合いを検査していない。変更して試す場合は入力を別の場所に取り出し、新しい出力先で計算する。
- `-Example` は既定でレビューを作る。`-StageReview:$false` で省略できる。自分の 3 ファイルを指定する場合は `-StageReview` を追加するとレビューを作る。個別には `-StageDiagnostics` と `-StageSection` を使える。
- 求解が失敗した場合、記録があれば [試行の診断](STAGE_DIAGNOSTICS.ja.md)を試みる。途中結果には完了ページを作らない。レビューは [断面図](STAGE_SECTION.ja.md)、[接触面](JOINT_REVIEW.ja.md)と独立検査の各対応範囲内で利用できる。すべての解析形式に対応するわけではない。

## SolidCraft の形状を使う

[Setup.ps1](../scripts/Setup.ps1) は `sources.lock.json` で指定した SolidCraft 0.20.0 の ZIP を検査し、同梱の README を残したまま展開する。Python と Rust の環境がすでに揃い、配布 ZIP を手元に保存している場合は、次の 1 行目だけで CAD を追加できる。ZIP の場所を実際のパスに合わせる。

```powershell
.\.venv\Scripts\python.exe scripts\install_solidcraft.py 'tools\downloads\solidcraft-0.20.0-windows-x64-portable.zip'
.\scripts\Invoke-Stages.ps1 -Design examples\layers.json -MeshSizeM 4 -StageReview
.\scripts\Invoke-Joints.ps1 -StageReview
```

2 行目は上下 2 層の地盤を生成し、載荷、除荷、上層の掘削まで計算する。3 行目は接触面で変位節点を分けてから解き、出力先の `analysis\index.html` にまとめる。どちらも CAD の GUI を開く必要はない。

メッシュを作り直さず地盤条件を比較するときは、形状だけを準備してから `-PreparedModel` を使う。準備時の地盤ファイルと、実際の解析に採用した地盤ファイルは区別して保管される。

```powershell
.\scripts\Invoke-Stages.ps1 -Design examples\layers.json -MeshSizeM 4 -PrepareOnly -OutputDirectory runs\model
.\scripts\Invoke-Stages.ps1 -PreparedModel runs\model\ground -GroundFile examples\ground-staged-small.json -StageFile examples\stages-small.json -StageReview
```

CAD ボディの記録がある場合、`index.html` の下段にボディごとの体積・平均鉛直有効応力と `stage-bodies.csv` が追加される。元の STEP 体積と変形前のメッシュ体積を比較できる。掘削や新設は前の工程末から無効化・有効化した要素の体積で表示する。ある工程でボディ全体が無効になったときは、応力を空欄にする。メッシュの JSON だけから解いた場合、STEP との照合はできないためこの表は作らない。

[CAD からの検証結果と再現方法](../interim/2026-12-13-cad-workflow/README.ja.md)

## 数値の読み方と再確認

`stage-summary.csv` は工程番号順に、変位の極値と節点番号、有効要素・節点数、独立に力を組み立てたときの相対残差を収録する。工程名は HTML で確認する。全変位には初期釣合いまでの変位を含み、最小 Z は変位成分を示す。開離・滑りは工程末の状態による面積率で、累積滑り量とは異なる。圧力は接触面の有効面積全体で平均し、拘束中・無効の点を除く。接触面積がゼロの工程では比率と平均圧を空欄にする。受理・棄却には初期釣合い中の試行も含む。検証用棄却は履歴の復元を確かめるため、例題が意図的に発生させたもの。

ジョブを移動するときはフォルダーごとコピーする。作成時と同じ版のスクリプトで次を実行すると、ソルバーを起動せずに `stage-review.json` のファイル一覧と SHA-256、PVD の参照先、工程表と HTML の再生成結果を照合できる。

```powershell
.\.venv\Scripts\python.exe scripts\stage_review.py 'runs\my case' --check
```

この検査は保存時からの変化を検出するためのもので、発行者の証明や再求解は行わない。独立力検査と VTU 照合が成功しても、連続解の精度や設計上の安全性は別途確かめる必要がある。

[実行試験と照合記録](../interim/2026-12-13-stage-examples/README.ja.md)
