# SolidCraft 0.20.0 から施工結果までの確認

2026 年 12 月 13 日、Windows x64 と PowerShell 7 で実施。[操作手順](../../docs/STAGE_EXAMPLES.ja.md) を参照。

## 初期導入

新規チェックアウトには `tools/solidcraft-0.20.0/solidcraft-0.20.0-windows-x64-portable/README.md` がすでに存在する。以前のセットアップでは親フォルダーが存在するだけで展開を拒否していた。修正後は [固定値](../../sources.lock.json) と ZIP の SHA-256 を比較し、配布ファイルと一致する既存のファイルはそのまま残す。README は改行コードの違いを許容する。異なる内容や配布元にないファイルを検出した場合は追加書き込みの前に停止する。

手元にあった ZIP の SHA-256 は `3375af3534a3a252bafc12b71d85da86d86e6293922b3dc86975aa45843734a8`。実際に展開して使用した CLI は `fa17c35d53443c5bd91dfe6cf648d46aa8151869d2259948ae2f101098340538`。配布物自体はコミットしない。Rust、Python は既存の環境を使い、セットアップのうち配布物をインストールする処理を実際に試した。

## 解析

- [2 層のモデル](../../examples/layers.json) を SolidCraft CLI からボディごとに STEP 出力し、Gmsh 4.15.2 でメッシュを生成。上下各 500 m³、指定寸法 4 m、Tet4、92 節点、248 要素、層間 26 三角形。初期釣合いから載荷、除荷、上層掘削までの 4 工程で独立力残差比は最大 5.371×10⁻⁹。掘削後は 124 要素、56 節点。形状だけを新たに準備してから再利用した場合も全工程の集計 CSV はバイト単位で一致した。
- [接触面を含むモデル](../../examples/joint-column.json) では共有面の 4 三角形を分離し、13 節点を追加。Tet10、126 節点、48 要素、64 接触積分点で 7 工程、18 増分を受理した。力の独立検査、地盤・積分点・接触点の VTU 照合と HTML の検査が完了した。
- 標準の K₀ 初期化で使う `soil-fem-stage-export/1` は要素ごとの結果のみを出力する。結果形式、独立検査の形式、要素次数を確認してからこの構成を受け入れる。高次要素の `/2` では積分点の検査とファイルを引き続き必須とする。
- 対象はコマンドファイルを指定した小規模な実計算。編集中の CAD に接続する `-Live` や、実大モデルの性能は別途検証が必要。

## 再現

リポジトリ直下で、既存のビルドと Python 環境を使う。検査用出力先は実行ごとに新しい名前を指定する。

```powershell
$d = 'interim/2026-12-13-cad-workflow'
.\.venv\Scripts\python.exe -m unittest discover -s $d
.\.venv\Scripts\python.exe -m unittest discover -s interim/2026-12-13-stage-examples
.\scripts\Invoke-Stages.ps1 -MeshSizeM 4 -StageReview -OutputDirectory 'runs/direct'
& "$d/verify_cli.ps1" -OutputDirectory 'runs/verify cad'
if ((Get-FileHash 'runs/direct/stage-summary.csv').Hash -ne (Get-FileHash 'runs/verify cad/reuse/stage-summary.csv').Hash) { throw 'Different quantities' }
```

## 同じ接触面で湿潤条件を解く

分離後の同じメッシュを再利用し、元の地盤条件を保存した上で水圧のある条件を指定した。全 7 工程で 24 増分の受理と検証用の 3 回の棄却を確認し、初期釣合いも含めると 28 増分を受理した。独立の湿潤接触力検査と出力検査を通過した。最終工程での面積平均有効圧は 89.4103 kPa。乾燥例とは工程入力も異なるため、水圧単独の効果を算出する対照実験には当たらない。

```powershell
.\scripts\Invoke-Stages.ps1 -PreparedModel 'runs/verify cad/dry/split' -GroundFile examples/ground-joint-water-mc.json -StageFile examples/stages-joint-water-cycle.json -StageReview -OutputDirectory 'runs/cad wet'
.\.venv\Scripts\python.exe scripts/stage_review.py 'runs/cad wet' --check
```

## ボディ別の工程表

`-StageReview` で CAD のボディ記録がある場合は、元の STEP、形状準備時と解析時の地盤条件、メッシュ生成記録を照合する。分離した接触面のある場合には分離前メッシュと分離定義も照合する。新しい一覧は `soil-fem-stage-review/2` を使い、旧 `/1` の確認時は既存の記録だけを検査する。

各要素の変形前体積は頂点 4 点のスカラー三重積から求める。Tet10 は断面図作成時に中間節点が辺の中点にあることを検査済みのものに限る。各工程の鉛直有効応力は要素ごとの体積平均値を有効要素の体積で加重する。過去の応力が保存されていても無効要素からは集計しない。構造部材の量、掘削後の土のほぐし率、工程内で元に戻る変化は含まない。

[別実装の検査](verify_bodies.py)は元の STEP を Gmsh で再計量し、VTU 側の節点座標・要素番号・有効応力を読み戻す。4 組の 22 工程で 44 行、396 項目が一致した。直接解析と形状再利用は同じモデルの反復である。2 層掘削では 500 m³ の上層が無効となり、下層の平均鉛直有効応力は除荷時 166.450125 kPa から掘削後 125.483375 kPa に変わった。工程表は Edge のオフライン表示で幅 375 px と 1,280 px の行数、表示幅、全リンクの参照先を検査した。

```powershell
.\.venv\Scripts\python.exe "$d/verify_bodies.py" runs/direct 'runs/verify cad/reuse' 'runs/verify cad/dry/analysis' 'runs/cad wet'
```

この照合は箱型で初期に全ボディが有効な 4 例用。実モデルでは曲面の近似などにより STEP とメッシュの体積が一致しないことがあり、両者を分けて表示する。
